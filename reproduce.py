#!/usr/bin/env python3
"""Verify the release or rebuild exhibits in a fresh, isolated directory."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
CODE = Path('Simulations/2026')

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def verify():
    inputs = json.loads((ROOT / 'reference/input-manifest.json').read_text())
    for row in inputs:
        p = ROOT / row['stored']
        content = gzip.decompress(p.read_bytes()) if p.suffix == '.gz' else p.read_bytes()
        if hashlib.sha256(content).hexdigest() != row['sha256']:
            raise RuntimeError('Input checksum mismatch: ' + row['path'])
    expected = json.loads((ROOT / 'reference/expected-manifest.json').read_text())
    for row in expected:
        if digest(ROOT / 'reference/expected' / row['path']) != row['sha256']:
            raise RuntimeError('Exhibit checksum mismatch: ' + row['path'])
    release = ROOT / 'SHA256SUMS'
    if release.exists():
        for line in release.read_text().splitlines():
            checksum, name = line.split('  ', 1)
            if digest(ROOT / name) != checksum:
                raise RuntimeError('Release checksum mismatch: ' + name)
    print(f'PASS: {len(inputs)} saved inputs and {len(expected)} reference exhibits verified.', flush=True)
    return inputs, expected

def prepare(output, inputs=()):
    if output.exists():
        raise RuntimeError(f'{output} already exists. Choose a fresh --output directory.')
    output.mkdir(parents=True)
    shutil.copytree(ROOT / CODE, output / CODE)
    (output / CODE / 'paper_inputs').mkdir(exist_ok=True)
    for row in inputs:
        src, dst = ROOT / row['stored'], output / row['path']
        dst.parent.mkdir(parents=True, exist_ok=True)
        if src.suffix == '.gz':
            dst.write_bytes(gzip.decompress(src.read_bytes()))
        else:
            shutil.copy2(src, dst)
    (output / 'logs').mkdir()

def execute(output, commands):
    env = os.environ.copy()
    for key in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS']:
        env[key] = '1'
    records = json.loads((output / 'run-log.json').read_text()) if (output / 'run-log.json').exists() else []
    for i, command in enumerate(commands, 1):
        start = time.monotonic()
        print('Running: ' + ' '.join(command), flush=True)
        log = output / 'logs' / f'{len(list((output / "logs").glob("*.log"))) + 1:02d}-{Path(command[2] if command[0] == "Rscript" else command[1]).stem}.log'
        with log.open('w') as stream:
            result = subprocess.run(command, cwd=output, env=env, stdout=stream, stderr=subprocess.STDOUT)
        records.append({'command': command, 'exit_code': result.returncode,
                        'elapsed_seconds': round(time.monotonic() - start, 3), 'log': str(log.relative_to(output))})
        (output / 'run-log.json').write_text(json.dumps(records, indent=2) + '\n')
        if result.returncode:
            print(log.read_text()[-6000:], file=sys.stderr)
            raise RuntimeError(f'Command failed; see {log}')
    return records

def R(name, *args):
    return ['Rscript', '--vanilla', str(CODE / name), *args]

def tables(output):
    commands = [
        [sys.executable, str(CODE / 'build_et_growing_paper_inputs.py')],
        R('build_paper_inputs.R'),
        R('build_conference_paper_inputs.R', '--tables-only'),
        R('build_decomposition_paper_inputs.R', '--tables-only'),
        R('build_ellison_ellison_paper_inputs.R', '--tables-only'),
        R('make_baseline_fast_output.R'),
        R('make_hc_sensitivity_output.R'),
    ]
    return execute(output, commands)

def compare_tables(output, expected):
    comparisons = []
    for row in expected:
        if not row['path'].endswith('.tex'):
            continue
        actual = output / row['path']
        matches = actual.exists() and digest(actual) == row['sha256']
        comparisons.append({'path': row['path'], 'exact_match': matches})
    (output / 'table-comparison.json').write_text(json.dumps(comparisons, indent=2) + '\n')
    failed = [r['path'] for r in comparisons if not r['exact_match']]
    if failed:
        raise RuntimeError('Generated tables differ from manuscript inputs: ' + ', '.join(failed))
    print(f'PASS: all {len(comparisons)} LaTeX inputs match the manuscript byte for byte.', flush=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['verify', 'tables', 'figures', 'smoke'])
    parser.add_argument('--output', type=Path, help='Fresh output directory; defaults to output/MODE')
    args = parser.parse_args()
    inputs, expected = verify()
    if args.mode == 'verify':
        return
    output = (args.output or ROOT / 'output' / args.mode).resolve()
    prepare(output, inputs if args.mode in ['tables', 'figures'] else json.loads((ROOT / 'reference/smoke-manifest.json').read_text()))
    if args.mode in ['tables', 'figures']:
        tables(output)
        compare_tables(output, expected)
    if args.mode == 'figures':
        execute(output, [R('build_conference_paper_inputs.R'), R('build_decomposition_paper_inputs.R'),
                        R('build_ellison_ellison_paper_inputs.R'), R('build_compact_nls_figures.R'),
                        R('analyze_size_adjusted_power.R')])
        figures = [r['path'] for r in expected if not r['path'].endswith('.tex')]
        if any(not (output / path).is_file() or (output / path).stat().st_size == 0 for path in figures):
            raise RuntimeError('One or more required figures were not generated.')
        print(f'PASS: all {len(figures)} required figures generated from archived numerical inputs.\n'
              'PDF metadata, fonts, and graphics versions can change the rendered bytes.', flush=True)
    if args.mode == 'smoke':
        execute(output, [R('check_nls_solver.R'), R('check_ee_growing_kernel.R'), R('check_growing_heteroskedastic.R'),
                        R('check_conference_bootstrap.R'),
                        R('run_conference_bootstrap.R', 'profile=smoke', 'n_cores=1',
                          'output_name=public_smoke', 'machine_label=replication')])
        print('PASS: formula checks, bootstrap checks, and a new tiny paired NLS simulation completed.', flush=True)
    print('Outputs: ' + str(output))

if __name__ == '__main__':
    main()
