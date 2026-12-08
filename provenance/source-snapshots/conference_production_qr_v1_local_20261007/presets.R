# presets.R
# Named scenario presets for pilot and paper-style simulation runs

baseline_smoothing_params <- function(n) {
  n <- as.integer(n)
  k0 <- as.integer(round(n^0.2 * log(n)))
  h0 <- 0.1 * n^(-1 / 5)
  list(
    tuning_label = "tun_base",
    k_label = "k0",
    h_label = "h0",
    k_n = k0,
    h_bw = h0
  )
}

smoothing_grid_params <- function(n) {
  n <- as.integer(n)
  base <- baseline_smoothing_params(n)
  k_grid <- as.integer(round(c(0.75, 1.0, 1.25) * base$k_n))
  h0 <- base$h_bw
  h_grid <- c(0.75, 1.0, 1.25) * h0

  list(
    list(
      tuning_label = "tun_base",
      k_label = "k0",
      h_label = "h0",
      k_n = k_grid[[2L]],
      h_bw = h_grid[[2L]]
    ),
    list(
      tuning_label = "tun_klow_hhigh",
      k_label = "klow",
      h_label = "hhigh",
      k_n = k_grid[[1L]],
      h_bw = h_grid[[3L]]
    ),
    list(
      tuning_label = "tun_khigh_hlow",
      k_label = "khigh",
      h_label = "hlow",
      k_n = k_grid[[3L]],
      h_bw = h_grid[[1L]]
    )
  )
}

stage_smoothing_params <- function(n, smoothing_grid = TRUE) {
  if (isTRUE(smoothing_grid)) {
    return(smoothing_grid_params(n))
  }
  list(baseline_smoothing_params(n))
}

make_stage_config <- function(model_type, n, heteroskedastic, delta_het,
                              J_values, M_sim, scenario_prefix, n_cores,
                              gamma_val = 0.3, smooth = NULL) {
  if (is.null(smooth)) {
    smooth <- baseline_smoothing_params(n)
  }
  cfg <- default_run_config()
  cfg$model_type <- model_type
  cfg$n <- as.integer(n)
  cfg$J_values <- as.integer(J_values)
  cfg$M_sim <- as.integer(M_sim)
  cfg$k_n <- smooth$k_n
  cfg$h_bw <- smooth$h_bw
  cfg$tuning_label <- smooth$tuning_label
  cfg$k_label <- smooth$k_label
  cfg$h_label <- smooth$h_label
  cfg$heteroskedastic <- heteroskedastic
  cfg$delta_het <- delta_het
  cfg$gamma_val <- gamma_val
  cfg$n_cores <- as.integer(n_cores)

  het_tag <- if (heteroskedastic) {
    sprintf("het_dh%s", format_tag(delta_het))
  } else {
    "hom"
  }

  cfg$scenario_name <- sprintf(
    "%s_n%d_%s_%s",
    scenario_prefix,
    as.integer(n),
    het_tag,
    smooth$tuning_label
  )
  cfg
}

append_stage_config_set <- function(configs, model_type, n, heteroskedastic,
                                    delta_het, J_values, M_sim,
                                    scenario_prefix, n_cores, gamma_val,
                                    smoothing_grid) {
  for (smooth in stage_smoothing_params(n, smoothing_grid)) {
    configs[[length(configs) + 1L]] <- make_stage_config(
      model_type = model_type,
      n = n,
      heteroskedastic = heteroskedastic,
      delta_het = delta_het,
      J_values = J_values,
      M_sim = M_sim,
      scenario_prefix = scenario_prefix,
      n_cores = n_cores,
      gamma_val = gamma_val,
      smooth = smooth
    )
  }
  configs
}

stage1_pilot_configs <- function(M_sim = 100L, n_cores = 1L,
                                 gamma_val = 0.3,
                                 n_values = c(100L, 250L, 500L),
                                 smoothing_grid = TRUE,
                                 delta_het_values = c(0.5)) {
  configs <- list()
  prefix <- sprintf("stage1_pilot_g%s", format_tag(gamma_val))
  for (model_type in c("ols", "nls")) {
    for (n in n_values) {
      configs <- append_stage_config_set(
        configs = configs,
        model_type = model_type,
        n = n,
        heteroskedastic = FALSE,
        delta_het = 1,
        J_values = c(0L, 3L),
        M_sim = M_sim,
        scenario_prefix = prefix,
        n_cores = n_cores,
        gamma_val = gamma_val,
        smoothing_grid = smoothing_grid
      )

      for (delta_het in delta_het_values) {
        configs <- append_stage_config_set(
          configs = configs,
          model_type = model_type,
          n = n,
          heteroskedastic = TRUE,
          delta_het = delta_het,
          J_values = c(0L, 3L),
          M_sim = M_sim,
          scenario_prefix = prefix,
          n_cores = n_cores,
          gamma_val = gamma_val,
          smoothing_grid = smoothing_grid
        )
      }
    }
  }
  configs
}

stage2_configs <- function(M_sim = 500L, n_cores = 1L,
                           scenario_prefix = "stage2_intermediate",
                           gamma_val = 0.3,
                           n_values = c(100L, 250L, 500L),
                           smoothing_grid = TRUE,
                           delta_het_values = c(0.5)) {
  configs <- list()
  prefix <- sprintf("%s_g%s", scenario_prefix, format_tag(gamma_val))
  for (model_type in c("ols", "nls")) {
    for (n in n_values) {
      configs <- append_stage_config_set(
        configs = configs,
        model_type = model_type,
        n = n,
        heteroskedastic = FALSE,
        delta_het = 1,
        J_values = 0:3,
        M_sim = M_sim,
        scenario_prefix = prefix,
        n_cores = n_cores,
        gamma_val = gamma_val,
        smoothing_grid = smoothing_grid
      )

      for (delta_het in delta_het_values) {
        configs <- append_stage_config_set(
          configs = configs,
          model_type = model_type,
          n = n,
          heteroskedastic = TRUE,
          delta_het = delta_het,
          J_values = 0:3,
          M_sim = M_sim,
          scenario_prefix = prefix,
          n_cores = n_cores,
          gamma_val = gamma_val,
          smoothing_grid = smoothing_grid
        )
      }
    }
  }
  configs
}

gamma_pilot_n500_configs <- function(gamma_values = c(0.2, 0.3, 0.4, 0.5),
                                     M_sim = 30L,
                                     n_cores = 1L,
                                     delta_het_values = c(NA, 1.0)) {
  configs <- list()
  for (model_type in c("ols", "nls")) {
    for (gamma_val in gamma_values) {
      for (delta_het in delta_het_values) {
        heteroskedastic <- !is.na(delta_het)
        cfg <- make_stage_config(
          model_type = model_type,
          n = 500L,
          heteroskedastic = heteroskedastic,
          delta_het = if (heteroskedastic) delta_het else 1,
          J_values = c(0L, 3L),
          M_sim = M_sim,
          scenario_prefix = sprintf("gamma_pilot_g%s", format_tag(gamma_val)),
          n_cores = n_cores
        )
        cfg$gamma_val <- gamma_val
        configs[[length(configs) + 1L]] <- cfg
      }
    }
  }
  configs
}

run_named_configs <- function(configs, base_dir, make_output = TRUE, alpha = 0.05) {
  for (config in configs) {
    config$base_dir <- base_dir
    cat("\n========================================\n")
    cat(sprintf(
      "Preset scenario: %s | model=%s | n=%d | heteroskedastic=%s | delta_het=%.3f | k=%d | h=%.6f | M=%d\n",
      config$scenario_name,
      config$model_type,
      config$n,
      config$heteroskedastic,
      config$delta_het,
      config$k_n,
      config$h_bw,
      config$M_sim
    ))
    cat("========================================\n")

    run_simulation_config(config)

    if (isTRUE(make_output)) {
      out_cfg <- default_output_config()
      out_cfg[names(config)[names(config) %in% names(out_cfg)]] <-
        config[names(config)[names(config) %in% names(out_cfg)]]
      out_cfg$base_dir <- base_dir
      out_cfg$alpha <- alpha
      out_cfg$make_plots <- !("tuning_label" %in% names(config)) ||
        identical(config$tuning_label, "tun_base")
      make_output_config_main(out_cfg)
    }
  }
}
