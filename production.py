#!/usr/bin/env python3
"""Run fresh Monte Carlo experiments, separate from frozen exhibit inputs."""
import argparse
from pathlib import Path
import sys
from reproduce import ROOT, CODE, verify, prepare, execute, R

def commands(family, workers):
    w = str(workers)
    if family == 'nls':
        return [
            R('run_conference_bootstrap.R', 'profile=production', f'n_cores={w}',
              'output_name=conference_production_qr_v1_local_20261007', 'machine_label=replication'),
            R('run_conference_bootstrap.R', 'profile=production', 'J_values=2,3',
              'true_beta=-0.75,2,-1', f'n_cores={w}',
              'output_name=conference_quadratic_qr_v1_local_20261007', 'machine_label=replication'),
            R('run_conference_bootstrap.R', 'profile=timing', 'n_cores=1',
              'output_name=conference_timing_qr_v1_local_20261007', 'machine_label=replication'),
            R('run_conference_bootstrap.R', 'profile=timing', 'n_values=100,400', 'J_values=2,3',
              'true_beta=-0.75,2,-1', 'dgp_values=h0,h1', 'M_sim=5', 'n_cores=1',
              'output_name=conference_timing_quadratic_qr_v1_local_20261007', 'machine_label=replication'),
            R('run_baseline_fast.R', 'M_sim=1000', 'B=399', f'n_cores={w}',
              'output_name=baseline_fast_qr_v1_local_20261007'),
            R('run_hc_sensitivity.R', 'M_sim=1000', 'B=399', f'n_cores={w}',
              'output_name=hc_sensitivity_main_20261008'),
            R('verify_hc_sensitivity.R'),
            R('make_baseline_fast_output.R'), R('make_hc_sensitivity_output.R'),
            R('build_conference_paper_inputs.R'),
        ]
    if family == 'growing':
        grid = ['n_values=100,400,800,1600', 'k_exponents=0.3333333333333333,0.4',
                'q_exponents=0.25,0.5', 'M=1000', 'B=399', f'workers={w}']
        out = []
        for stem in ['nonnested_series', 'controlled_overlap', 'additive_dimension']:
            tag = stem + '_larger_k_20261013'
            out += [R('run_' + stem + '.R', *grid, 'output_name=' + tag),
                    R('make_' + stem + '_output.R', tag)]
        for mode, tag in [('univariate', 'ee_kernel_univariate_20261013'),
                          ('additive', 'ee_series_additive_20261013')]:
            out += [R('run_ee_growing_kernel.R', 'mode=' + mode, 'output_name=' + tag, f'workers={w}'),
                    R('make_ee_growing_kernel_output.R', tag)]
        out += [R('run_matched_release.R', w),
                [sys.executable, str(CODE / 'make_matched_kernel_output.py')],
                R('run_kernel_calibrated_n400.R', w),
                [sys.executable, str(CODE / 'make_kernel_calibrated_n400_output.py')]]
        for mode, tag in [('univariate', 'growing_het_univariate_20261013'),
                          ('additive', 'growing_het_additive_capped_20261128')]:
            out += [R('run_growing_heteroskedastic.R', 'mode=' + mode, 'output_name=' + tag, f'workers={w}'),
                    R('make_growing_heteroskedastic_output.R', tag)]
        out += [R('run_het_kernel_calibrated.R', w),
                [sys.executable, str(CODE / 'build_et_growing_paper_inputs.py')]]
        return out
    if family == 'diagnostics':
        return [
            R('run_decomposition.R', f'n_cores={w}', 'make_plots=false',
              'output_name=decomposition_main_nls_het_20260929'),
            R('run_decomposition.R', f'n_cores={w}', 'make_plots=false', 'J_values=2,3',
              'true_beta=-0.75,2,-1', 'output_name=decomposition_quadratic_round_20260930'),
            R('build_decomposition_paper_inputs.R'),
            R('run_ellison_ellison.R', f'n_cores={w}', 'J_values=0,1,2,3', 'make_plots=false',
              'output_name=ellison_ellison_main_20260930'),
            R('run_ellison_ellison.R', f'n_cores={w}', 'J_values=5', 'make_plots=false',
              'output_name=ellison_ellison_J5_20260930'),
            R('build_ellison_ellison_paper_inputs.R'),
            R('run_archived_designs.R', w),
            R('build_compact_nls_figures.R'), R('analyze_size_adjusted_power.R'),
            R('run_bootstrap_unified.R', 'M_sim=1000', 'B_fast=399', 'model_types=ols',
              'heteroskedastic_values=false', 'variance_estimator=hc1', 'multiplier_type=both',
              f'n_cores={w}', 'output_name=bootstrap_multiplier_dual_hc1_ols_hom_n100_n400_h0h1_M1000_B399'),
            R('run_bootstrap_unified.R', 'M_sim=1000', 'B_fast=399', 'model_types=nls',
              'heteroskedastic_values=true', 'variance_estimator=hc1', 'multiplier_type=both',
              f'n_cores={w}', 'output_name=bootstrap_multiplier_dual_hc1_nls_het_n100_n400_h0h1_M1000_B399'),
        ]
    raise ValueError(family)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('family', choices=['nls', 'growing', 'diagnostics'])
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--list', action='store_true', help='Print commands without running simulations')
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be positive')
    plan = commands(args.family, args.workers)
    if args.list:
        for command in plan:
            print(' '.join(command))
        return
    if args.family == 'growing':
        # Fail before starting expensive simulations if the report dependencies are absent.
        import numpy
        import pandas
    verify()
    output = (args.output or ROOT / 'output' / ('production-' + args.family)).resolve()
    prepare(output)
    if args.family == 'diagnostics':
        # Only parameter metadata is consumed from these snapshots, never saved test statistics.
        import json, shutil
        for row in json.loads((ROOT / 'reference/input-manifest.json').read_text()):
            if '/results/stage2_final_hc1_' in row['path']:
                target = output / 'design-inputs' / Path(row['path']).relative_to(CODE / 'results')
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(ROOT / row['stored'], target)
    execute(output, plan)
    print('Fresh simulation outputs: ' + str(output))

if __name__ == '__main__':
    main()
