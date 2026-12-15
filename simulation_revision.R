## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE, warning = FALSE, message = FALSE)

library(purrr); library(pbmcapply); library(Rcpp)
library(NIsim); library(MASS); library(ggplot2);library(forcats)
library(RNifti); library(parallel); library(knitr)
library(SiMMR); library(dplyr); library(tidyr);   library(ade4)
library(ggpubr); library(grid); library(patchwork); library(Matrix)
library(dcortools)


# Run from the repository root.


## -----------------------------------------------------------------------------
source("functions_UGEE3.R")

# ---- Rcpp smart loader ----

cpp_files <- c(
  "ABCD/ugee1_general_V3.cpp",
  "ABCD/ugee3_general_V3.cpp",
  "UGEE1\ Test/chisq_stat.cpp"
)

cache_dir <- "rcpp_cache"
dir.create(cache_dir, showWarnings = FALSE)

for (cpp in cpp_files) {
  cpp_basename <- tools::file_path_sans_ext(basename(cpp))
  so_file <- file.path(cache_dir, paste0(cpp_basename, .Platform$dynlib.ext))
  stamp_file <- paste0(so_file, ".stamp")  # to store source timestamp

  needs_compile <- TRUE
  if (file.exists(so_file) && file.exists(cpp)) {
    cpp_mtime <- file.info(cpp)$mtime
    stamp_mtime <- if (file.exists(stamp_file)) readLines(stamp_file, warn = FALSE) else ""
    if (identical(as.character(cpp_mtime), stamp_mtime)) {
      needs_compile <- FALSE
    }
  }

  if (needs_compile) {
    message("Compiling ", cpp, " ...")
    sourceCpp(cpp, cacheDir = cache_dir)
    writeLines(as.character(file.info(cpp)$mtime), stamp_file)
  } else {
    dyn.load(so_file)
  }
}


## -----------------------------------------------------------------------------
## FILE PATHS ##
# resultdir1 <- "./simulation/simresult1" # five models 
# resultdir2 <- "./simulation/simresult2" # six models, two for ugee1
# resultdir3 <- "./simulation/simresult2_UGEE3" # scenarios just for UGEE 3
# resultdir4 <- "./simulation/simresult2_noSIMMR" # scenarios just for UGEE 3
# resultdir5 <- "./simulation/simresult3" # no correlation, group*modality
# resultdir6 <- "./simulation/simresult3_noSIMMR" # no correlation, group*modality
# resultdir10 <- "UGEE3.0/simulation/simresult5_final" # no correlation, group*modality
# resultdir11 <- "./simulation/simresult6_final" # no correlation, group*modality, group + modality
# resultdir12 <- "./simulation/simresult7_final" # no correlation, group*modality, group + modality, NEW FUNCTIONS
# resultdir13 <- "./simulation/simresult8_final" # within correlation = 0/0.8, group*modality, group + modality, NEW FUNCTIONS
resultdir13 <- "./simulation/simresult_revision" # revision simulations for reviewer response

dir.create(resultdir13, showWarnings = FALSE, recursive = TRUE)


## -----------------------------------------------------------------------------
simConfig <- list(
  
  # DISTANCE MATRICES 
  mu_d = 0, # fixed
  se_d = 0.2, # fixed
  within_rho_indep = 0, 
  within_rho_high = 0.8, 
  between_rho_low = 0.2,
  between_rho_high = 0.8,
  pdim = 4, # fixed
  ndist = 3, # fixed

  # DATA GENERATION SETTING
  nsub = c(50, 75, 100, 150, 200),
  prob = 0.5, # being healthy
  
  # SIMULATION SETTING
  nsim = 500,
  ncores = 7,
  nperm = 100
)

# For results, we want to evaluate type I error, power
## All scenarios needed
scenarios1 <- tibble(
  DifferenceType = c("Null",
                     rep("Modality", 2),
                     rep("Group", 2),
                     rep("Modality_And_Group", 4)),
  Subcategory = c("Null",
                  "Second", "Both",
                  "Scale", "Location",
                  "Second_And_Scale", "Both_And_Scale",
                  "Second_And_Location", "Both_And_Location")
) %>%
  expand_grid(
    Within_correlation = c("Independent", "Moderate")
  )

scenarios2 <- expand.grid(
  Subcategory = c("Second_By_Scale", "Both_By_Scale", "Second_By_Location", "Both_By_Location"),
  True_Correlation = c("Independent", "Exchangeable_Low", "Exchangeable_High"),
  Working_Correlation = c("Independent", "Exchangeable")
) %>%
  mutate(DifferenceType = "Modality_By_Group") %>%
  relocate(DifferenceType, .before = everything())

results_all1 <- expand_grid(scenarios1, nsub = simConfig$nsub) %>% 
  mutate(
    # SIMMR
    power_dempster = NA, 
    power_pc = NA, 
    # UGEE1
    power_ugee1_scale = NA, 
    power_ugee1_location = NA, 
    power_ugee1_joint = NA,
    # UGEE3_main
    power_ugee3_second = NA, 
    power_ugee3_both = NA, 
    power_ugee3_scale = NA, 
    power_ugee3_location = NA, 
    power_ugee3_second_scale = NA,
    power_ugee3_second_location = NA,
    power_ugee3_both_scale = NA,
    power_ugee3_both_location = NA,
    power_ugee3_joint = NA,
    # Estimates
    beta_ugee1 = NA,  # all betas
    beta_ugee3 = NA,
    sigmabeta_ugee1 = NA, # all sigmas
    sigmabeta_ugee3 = NA
    ) %>%
  mutate(resultfile = file.path(resultdir13, DifferenceType, Subcategory, 
                                Within_correlation,
                                paste0("nsub", nsub))) %>% 
  distinct() %>%
  as.data.frame() %>% 
  arrange(nsub)

results_all2 <- expand_grid(scenarios2, nsub = simConfig$nsub) %>% 
  mutate(
    # UGEE1
    power_ugee1_scale = NA, 
    power_ugee1_location = NA, 
    power_ugee1_joint = NA,
    # UGEE3_interaction
    power_ugee3_second_scale = NA, 
    power_ugee3_second_location = NA, 
    power_ugee3_both_scale = NA, 
    power_ugee3_both_location = NA, 
    power_ugee3_joint = NA,
    # Estimates
    beta_ugee1 = NA,  # all betas
    beta_ugee3 = NA,
    sigmabeta_ugee1 = NA, # all sigmas
    sigmabeta_ugee3 = NA
    ) %>%
  # arrange(DifferenceType, Subcategory, nsub) %>%
  mutate(resultfile = file.path(resultdir13, DifferenceType, Subcategory, 
                                True_Correlation, Working_Correlation,
                                paste0("nsub", nsub))) %>% 
  
  distinct() %>%
  as.data.frame() %>% 
  arrange(nsub)

run_r1c8_sensitivity <- function(nsim = as.integer(Sys.getenv("R1C8_NSIM", "500")),
                                 ncores = as.integer(Sys.getenv("R1C8_NCORES", simConfig$ncores)),
                                 seed = 20260709,
                                 residual_dist = Sys.getenv("R1C8_RESIDUAL", "t"),
                                 t_df = as.numeric(Sys.getenv("R1C8_T_DF", "3"))) {
  residual_dist <- match.arg(residual_dist, c("normal", "t"))
  resultdir <- if (residual_dist == "t") {
    file.path(resultdir13, "R1C8_heavy_tail_mixed_sign", paste0("df", t_df))
  } else {
    file.path(resultdir13, "R1C8_heavy_tail_mixed_sign", "normal")
  }
  dir.create(resultdir, showWarnings = FALSE, recursive = TRUE)

  beta_null <- rep(0, 9)
  beta_mixed <- c(0.00, 0.03, -0.05, 0.02, -0.02, 0.00, 0.00, 0.00, 0.00)
  settings <- expand_grid(
    setting = c("Type I error", "Mixed-sign alternative"),
    nsub = c(50, 100, 200)
  ) %>%
    mutate(
      beta = ifelse(setting == "Type I error", I(list(beta_null)), I(list(beta_mixed))),
      estimand = ifelse(setting == "Type I error", "Type I error", "Power")
    )

  covariance_mat <- diag(simConfig$se_d^2, simConfig$pdim * simConfig$ndist)
  split_indices <- split(seq_len(ncol(covariance_mat)), rep(seq_len(simConfig$ndist), each = simConfig$pdim))

  # The mixture representation z * sqrt((df-2)/W), W ~ chisq(df), applies ONE
  # shared scale factor per subject across all pdim*ndist columns. A subject
  # with a small W draw gets every feature blown up simultaneously, and that
  # single subject then appears in n-1 pairs -- a high-leverage subject, not
  # independent pairwise outliers. Capping pairwise distances after the fact
  # cannot fix this: many of that subject's pairs still get pinned near the
  # cap together. Instead we floor W itself (from below), which bounds the
  # scale factor (from above) at the subject level -- the actual source of
  # the unbounded tail -- before any distances are computed.
  trunc_q <- as.numeric(Sys.getenv("R1C8_TRUNC_Q", "0.95"))
  w_floor <- if (residual_dist == "t") stats::qchisq(1 - trunc_q, df = t_df) else NA_real_

  rmv_residual <- function(n) {
    z <- mvrnorm(n, mu = rep(simConfig$mu_d, simConfig$pdim * simConfig$ndist),
                 Sigma = covariance_mat)
    if (residual_dist == "normal") {
      return(z)
    }
    w <- pmax(stats::rchisq(n, df = t_df), w_floor)
    z * sqrt((t_df - 2) / w)
  }

  # After bounding the per-subject scale factor above, exp(D) is bounded and
  # has finite moments of all orders, so mean-matching is well-defined again.
  make_distance_list <- function(mat_d) {
    lapply(split_indices, function(idx) dist(mat_d[, idx], diag = TRUE, upper = TRUE))
  }

  estimate_cp <- function(n_est = as.integer(Sys.getenv("R1C8_CP_NEST", "5000"))) {
    if (residual_dist == "normal") {
      m_seq <- 0:100
      cp_sum <- sum(((4 * simConfig$se_d^2)^(m_seq / 2) / factorial(m_seq)) *
                      gamma((simConfig$pdim + m_seq) / 2) / gamma(simConfig$pdim / 2))
      return(log(cp_sum))
    }

    est_d <- as.vector(dist(rmv_residual(n_est)[, split_indices[[1]]],
                            diag = TRUE, upper = TRUE))
    max_est <- max(est_d)
    max_est + log(mean(exp(est_d - max_est)))
  }

  set.seed(20260709)
  cp <- estimate_cp()

  one_r1c8_sim <- function(nsub, beta, W, delta_22, delta_12) {
    res <- make_distance_list(rmv_residual(nsub))

    Glist <- lapply(1:simConfig$ndist, function(i) {
      offset <- switch(i,
                       0,
                       beta[2],
                       beta[2] + beta[3])
      interaction_term <- switch(i,
                                 matrix(0, nsub, nsub),
                                 beta[6] * delta_22 + beta[7] * delta_12,
                                 (beta[6] + beta[8]) * delta_22 + (beta[7] + beta[9]) * delta_12)
      exp(beta[1] + offset +
            beta[4] * delta_22 + beta[5] * delta_12 +
            interaction_term +
            as.matrix(res[[i]]) - cp)
    })

    fit <- ugee3_general(dij_all = Glist, grp_all = W)
    as.numeric(getwald(fit, terms = 2:5))
  }

  set.seed(seed)
  out <- vector("list", nrow(settings))

  for (i in seq_len(nrow(settings))) {
    row <- settings[i, ]
    resultfile <- file.path(resultdir,
                            gsub("[^A-Za-z0-9]+", "_", tolower(row$setting)),
                            paste0("nsub", row$nsub))
    dir.create(resultfile, showWarnings = FALSE, recursive = TRUE)
    message("Running R1C8 sensitivity: ", row$setting, ", n = ", row$nsub)

    group <- delta_w(row$nsub, simConfig$prob)
    pvals <- unlist(pbmclapply(seq_len(nsim), function(sim) {
      tryCatch(
        one_r1c8_sim(nsub = row$nsub, beta = row$beta[[1]],
                     W = group$W, delta_22 = group$delta_W22,
                     delta_12 = group$delta_W12),
        error = function(e) NA_real_
      )
    }, mc.cores = ncores, mc.set.seed = TRUE))

    sim_result <- data.frame(sim = seq_along(pvals), p_ugee3_omnibus = pvals)
    saveRDS(sim_result, file.path(resultfile, "results.rds"))
    write.csv(sim_result, file.path(resultfile, "results.csv"), row.names = FALSE)

    rejection_rate <- mean(pvals <= 0.05, na.rm = TRUE)
    n_success <- sum(!is.na(pvals))

    out[[i]] <- data.frame(
      setting = row$setting,
      estimand = row$estimand,
      nsub = row$nsub,
      residual_distribution = ifelse(residual_dist == "t", paste0("multivariate t(df=", t_df, ")"), "normal"),
      within_correlation = 0,
      between_correlation = 0,
      beta = paste(row$beta[[1]], collapse = ", "),
      nsim = nsim,
      n_success = n_success,
      n_failed = nsim - n_success,
      ugee_multi_omnibus_rejection_rate = rejection_rate,
      monte_carlo_se = sqrt(rejection_rate * (1 - rejection_rate) / n_success)
    )
  }

  summary <- bind_rows(out)
  saveRDS(summary, file.path(resultdir, "r1c8_sensitivity_summary.rds"))
  write.csv(summary, file.path(resultdir, "r1c8_sensitivity_summary.csv"), row.names = FALSE)
  print(summary)
  invisible(summary)
}

plot_r1c8_noise_comparison <- function(t_df = 3) {
  resultdir <- file.path(resultdir13, "R1C8_heavy_tail_mixed_sign")
  normal_dat <- read.csv(file.path(resultdir, "normal", "r1c8_sensitivity_summary.csv"))
  t_dat <- read.csv(file.path(resultdir, paste0("df", t_df), "r1c8_sensitivity_summary.csv"))
  dat <- bind_rows(normal_dat, t_dat)

  t_label <- paste0("t(df = ", t_df, ")")
  dat$Noise <- factor(dat$residual_distribution,
                      levels = c("normal", paste0("multivariate t(df=", t_df, ")")),
                      labels = c("Normal", t_label))
  dat$Panel <- factor(dat$estimand,
                      levels = c("Type I error", "Power"),
                      labels = c("Type I Error", "Power"))

  color_values <- setNames(c("#377eb8", "#4daf4a"), c("Normal", t_label))
  linetype_values <- setNames(c("solid", "dashed"), c("Normal", t_label))

  p <- ggplot(dat, aes(x = nsub, y = ugee_multi_omnibus_rejection_rate,
                       color = Noise, linetype = Noise)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    geom_hline(data = data.frame(Panel = factor("Type I Error",
                                                levels = c("Type I Error", "Power")),
                                 yintercept = 0.05),
               aes(yintercept = yintercept),
               color = "black", linetype = "dashed", alpha = 0.7, linewidth = 0.5) +
    facet_wrap(~ Panel, nrow = 1, scales = "free_y") +
    scale_x_continuous(breaks = c(50, 100, 200)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.08))) +
    scale_color_manual(values = color_values) +
    scale_linetype_manual(values = linetype_values) +
    labs(x = "Sample Size", y = "Rejection Rate", color = "Noise", linetype = "Noise") +
    theme_bw() +
    theme(
      legend.position = "top",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 11),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      strip.text = element_text(size = 12, face = "bold"),
      panel.grid.minor = element_blank(),
      legend.key.width = unit(1.2, "cm")
    )

  ggsave(file.path(resultdir, paste0("r1c8_normal_vs_tdf", t_df, "_plot.pdf")),
         p, width = 7.2, height = 3.6, dpi = 600)
  ggsave(file.path(resultdir, paste0("r1c8_normal_vs_tdf", t_df, "_plot.png")),
         p, width = 7.2, height = 3.6, dpi = 600)
  invisible(p)
}

plot_r1c8_noise_distribution_comparison <- function(t_df = 3,
                                                    x_limit = 2) {
  resultdir <- file.path(resultdir13, "R1C8_heavy_tail_mixed_sign")
  dir.create(resultdir, showWarnings = FALSE, recursive = TRUE)

  normal_sd <- simConfig$se_d
  t_scale <- normal_sd * sqrt((t_df - 2) / t_df)
  x <- seq(-x_limit, x_limit, length.out = 4000)
  t_label <- paste0("Scaled t(df = ", t_df, ")")
  color_values <- setNames(c("#377eb8", "#4daf4a"), c("Normal", t_label))

  plot_dat <- expand_grid(
    Value = x,
    Noise = c("Normal", t_label)
  ) %>%
    mutate(
      Density = ifelse(
        Noise == "Normal",
        dnorm(Value, mean = simConfig$mu_d, sd = normal_sd),
        dt((Value - simConfig$mu_d) / t_scale, df = t_df) / t_scale
      ),
      Noise = factor(Noise, levels = c("Normal", t_label))
    )

  base_theme <- theme_bw() +
    theme(
      legend.position = "top",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 11),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      strip.text = element_text(size = 12, face = "bold"),
      panel.grid.minor = element_blank()
    )

  p_linear <- ggplot(plot_dat, aes(x = Value, y = Density, color = Noise)) +
    geom_line(linewidth = 0.9) +
    scale_color_manual(values = color_values) +
    labs(title = "Theoretical PDF", x = "Residual feature value",
         y = "Density", color = "Noise distribution") +
    base_theme

  p_log <- ggplot(plot_dat, aes(x = Value, y = Density, color = Noise)) +
    geom_line(linewidth = 0.9) +
    scale_y_log10(labels = scales::label_scientific()) +
    scale_color_manual(values = color_values) +
    labs(title = "Theoretical PDF on log scale", x = "Residual feature value",
         y = "Density (log10)", color = "Noise distribution") +
    base_theme

  p <- p_linear + p_log +
    plot_layout(guides = "collect") +
    plot_annotation(
      theme = theme(legend.position = "top"),
      caption = paste0("Both distributions have variance ", normal_sd^2,
                       "; scaled t uses scale = ", round(t_scale, 4), ".")
    ) &
    theme(legend.position = "top")

  p <- p +
    labs(x = "Residual feature value", y = "Theoretical density",
         color = "Noise distribution")

  ggsave(file.path(resultdir, paste0("r1c8_noise_distribution_comparison_df", t_df, ".pdf")),
         p, width = 8.2, height = 3.8, dpi = 600)
  ggsave(file.path(resultdir, paste0("r1c8_noise_distribution_comparison_df", t_df, ".png")),
         p, width = 8.2, height = 3.8, dpi = 600)
  invisible(p)
}

run_r2c3_bootstrap_calibration <- function(
    nsim = as.integer(Sys.getenv("R2C3_NSIM", "100")),
    nboot = as.integer(Sys.getenv("R2C3_NBOOT", "100")),
    ncores = as.integer(Sys.getenv("R2C3_NCORES", simConfig$ncores)),
    sample_sizes = as.integer(strsplit(Sys.getenv("R2C3_NSUB", "50,100,200"), ",")[[1]]),
    seed = 20260709) {

  resultdir <- file.path(resultdir13, "R2C3_bootstrap_calibration")
  dir.create(resultdir, showWarnings = FALSE, recursive = TRUE)

  wald_stat <- function(theta, Sigma, terms) {
    betahat <- theta[terms]
    sigma_betahat <- Sigma[terms, terms]
    as.numeric(t(betahat) %*% ginv(sigma_betahat) %*% betahat)
  }

  fit_ugee3 <- function(Glist, W) {
    fit <- ugee3_general(dij_all = Glist, grp_all = W)
    list(
      theta = fit$theta,
      Sigma = fit$Sigma_theta,
      stat = wald_stat(fit$theta, fit$Sigma_theta, terms = 2:5),
      p_asym = as.numeric(getwald(fit, terms = 2:5))
    )
  }

  one_null_dataset <- function(nsub) {
    group <- delta_w(nsub, simConfig$prob)
    residual_mats <- mat_res(nsub, mu_d = simConfig$mu_d, se_d = simConfig$se_d,
                             within_rho = simConfig$within_rho_high,
                             between_rho = 0,
                             pdim = simConfig$pdim)
    Glist <- lapply(seq_len(simConfig$ndist), function(i) {
      exp(as.matrix(residual_mats$distance_list_ori[[i]]) - residual_mats$c_p)
    })
    list(Glist = Glist, W = group$W)
  }

  one_sim <- function(nsub, sim_id) {
    dat <- one_null_dataset(nsub)
    fit0 <- tryCatch(fit_ugee3(dat$Glist, dat$W), error = function(e) NULL)
    if (is.null(fit0)) {
      return(data.frame(sim = sim_id, p_asym = NA_real_, p_boot = NA_real_,
                        nboot_success = 0L))
    }

    boot_theta <- matrix(NA_real_, nrow = nboot, ncol = 4)
    for (b in seq_len(nboot)) {
      idx <- sample(seq_len(nsub), size = nsub, replace = TRUE)
      Gboot <- lapply(dat$Glist, function(g) g[idx, idx, drop = FALSE])
      Wboot <- dat$W[idx]
      fitb <- tryCatch(fit_ugee3(Gboot, Wboot), error = function(e) NULL)
      if (!is.null(fitb)) {
        boot_theta[b, ] <- fitb$theta[2:5]
      }
    }

    boot_theta <- boot_theta[stats::complete.cases(boot_theta), , drop = FALSE]
    nboot_success <- nrow(boot_theta)
    if (nboot_success < 10) {
      p_boot <- NA_real_
    } else {
      centered <- sweep(boot_theta, 2, fit0$theta[2:5], "-")
      cov_boot <- stats::cov(boot_theta)
      boot_stats <- apply(centered, 1, function(x) {
        as.numeric(t(x) %*% ginv(cov_boot) %*% x)
      })
      stat0 <- as.numeric(t(fit0$theta[2:5]) %*% ginv(cov_boot) %*% fit0$theta[2:5])
      p_boot <- (sum(boot_stats >= stat0, na.rm = TRUE) + 1) / (sum(!is.na(boot_stats)) + 1)
    }

    data.frame(sim = sim_id, p_asym = fit0$p_asym, p_boot = p_boot,
               nboot_success = nboot_success)
  }

  set.seed(seed)
  all_results <- lapply(sample_sizes, function(nsub) {
    message("Running R2C3 bootstrap calibration: n = ", nsub,
            ", nsim = ", nsim, ", nboot = ", nboot)
    sim_results <- bind_rows(pbmclapply(seq_len(nsim), function(sim_id) {
      one_sim(nsub = nsub, sim_id = sim_id)
    }, mc.cores = ncores, mc.set.seed = TRUE))
    sim_results$nsub <- nsub
    write.csv(sim_results,
              file.path(resultdir, paste0("r2c3_bootstrap_n", nsub, ".csv")),
              row.names = FALSE)
    sim_results
  }) %>% bind_rows()

  summary <- all_results %>%
    group_by(nsub) %>%
    summarize(
      nsim = n(),
      asym_success = sum(!is.na(p_asym)),
      boot_success = sum(!is.na(p_boot)),
      type1_asym = mean(p_asym <= 0.05, na.rm = TRUE),
      type1_boot = mean(p_boot <= 0.05, na.rm = TRUE),
      mean_nboot_success = mean(nboot_success, na.rm = TRUE),
      .groups = "drop"
    )

  write.csv(all_results, file.path(resultdir, "r2c3_bootstrap_all_results.csv"),
            row.names = FALSE)
  write.csv(summary, file.path(resultdir, "r2c3_bootstrap_summary.csv"),
            row.names = FALSE)
  print(summary)
  invisible(summary)
}

run_r2c3_subject_bootstrap_original_design <- function(
    nsim = as.integer(Sys.getenv("R2C3_ORIG_NSIM", "100")),
    nboot = as.integer(Sys.getenv("R2C3_ORIG_NBOOT", "200")),
    ncores = as.integer(Sys.getenv("R2C3_ORIG_NCORES", simConfig$ncores)),
    sample_sizes = as.integer(strsplit(Sys.getenv("R2C3_ORIG_NSUB", "50,75,100,150,200"), ",")[[1]]),
    seed = 20260710) {

  resultdir <- file.path(resultdir13, "R2C3_subject_bootstrap_original_design")
  dir.create(resultdir, showWarnings = FALSE, recursive = TRUE)

  original_results <- readRDS(file.path(resultdir13, "..", "simresult9_final", "sce_results1.rds"))
  names(original_results)[names(original_results) == "power_ugee3_joint"] <- "power_ugee3_omnibus"
  original_null <- original_results %>%
    filter(DifferenceType == "Null",
           Subcategory == "Null",
           Within_correlation == "Moderate") %>%
    select(nsub, original_asym_type1 = power_ugee3_omnibus)

  wald_stat <- function(theta, Sigma, terms) {
    betahat <- theta[terms]
    sigma_betahat <- Sigma[terms, terms]
    as.numeric(t(betahat) %*% ginv(sigma_betahat) %*% betahat)
  }

  fit_ugee3 <- function(Glist, W) {
    fit <- ugee3_general(dij_all = Glist, grp_all = W)
    list(
      theta = fit$theta,
      Sigma = fit$Sigma_theta,
      stat = wald_stat(fit$theta, fit$Sigma_theta, terms = 2:5),
      p_asym = as.numeric(getwald(fit, terms = 2:5))
    )
  }

  one_null_dataset <- function(nsub) {
    residual_mats <- mat_res(nsub, mu_d = simConfig$mu_d, se_d = simConfig$se_d,
                             within_rho = simConfig$within_rho_high,
                             between_rho = 0,
                             pdim = simConfig$pdim)
    lapply(seq_len(simConfig$ndist), function(i) {
      exp(as.matrix(residual_mats$distance_list_ori[[i]]) - residual_mats$c_p)
    })
  }

  one_sim <- function(nsub, W, sim_id) {
    Glist <- one_null_dataset(nsub)
    fit0 <- tryCatch(fit_ugee3(Glist, W), error = function(e) NULL)
    if (is.null(fit0)) {
      return(data.frame(
        sim = sim_id,
        p_asym = NA_real_,
        p_boot_studentized = NA_real_,
        p_boot_empirical_cov = NA_real_,
        nboot_success = 0L
      ))
    }

    boot_theta <- matrix(NA_real_, nrow = nboot, ncol = 4)
    boot_studentized <- rep(NA_real_, nboot)
    for (b in seq_len(nboot)) {
      idx <- sample(seq_len(nsub), size = nsub, replace = TRUE)
      Gboot <- lapply(Glist, function(g) g[idx, idx, drop = FALSE])
      Wboot <- W[idx]
      fitb <- tryCatch(fit_ugee3(Gboot, Wboot), error = function(e) NULL)
      if (!is.null(fitb)) {
        centered <- fitb$theta[2:5] - fit0$theta[2:5]
        boot_theta[b, ] <- fitb$theta[2:5]
        boot_studentized[b] <- as.numeric(
          t(centered) %*% ginv(fitb$Sigma[2:5, 2:5]) %*% centered
        )
      }
    }

    boot_theta <- boot_theta[stats::complete.cases(boot_theta), , drop = FALSE]
    boot_studentized <- boot_studentized[!is.na(boot_studentized)]
    nboot_success <- nrow(boot_theta)

    p_boot_studentized <- if (length(boot_studentized) < 20) {
      NA_real_
    } else {
      (sum(boot_studentized >= fit0$stat) + 1) / (length(boot_studentized) + 1)
    }

    p_boot_empirical_cov <- if (nboot_success < 20) {
      NA_real_
    } else {
      centered_mat <- sweep(boot_theta, 2, fit0$theta[2:5], "-")
      cov_boot <- stats::cov(boot_theta)
      boot_stats <- apply(centered_mat, 1, function(x) {
        as.numeric(t(x) %*% ginv(cov_boot) %*% x)
      })
      stat0 <- as.numeric(t(fit0$theta[2:5]) %*% ginv(cov_boot) %*% fit0$theta[2:5])
      (sum(boot_stats >= stat0, na.rm = TRUE) + 1) / (sum(!is.na(boot_stats)) + 1)
    }

    data.frame(
      sim = sim_id,
      p_asym = fit0$p_asym,
      p_boot_studentized = p_boot_studentized,
      p_boot_empirical_cov = p_boot_empirical_cov,
      nboot_success = nboot_success
    )
  }

  set.seed(seed)
  all_results <- lapply(sample_sizes, function(nsub) {
    message("Running R2C3 original-design subject bootstrap: n = ", nsub,
            ", nsim = ", nsim, ", nboot = ", nboot)
    group <- delta_w(nsub, simConfig$prob)
    sim_results <- bind_rows(pbmclapply(seq_len(nsim), function(sim_id) {
      one_sim(nsub = nsub, W = group$W, sim_id = sim_id)
    }, mc.cores = ncores, mc.set.seed = TRUE))
    sim_results$nsub <- nsub
    write.csv(sim_results,
              file.path(resultdir, paste0("r2c3_original_design_n", nsub, ".csv")),
              row.names = FALSE)
    sim_results
  }) %>% bind_rows()

  summary <- all_results %>%
    group_by(nsub) %>%
    summarize(
      nsim = n(),
      asym_success = sum(!is.na(p_asym)),
      boot_success = sum(!is.na(p_boot_studentized)),
      type1_asym = mean(p_asym <= 0.05, na.rm = TRUE),
      type1_boot_studentized = mean(p_boot_studentized <= 0.05, na.rm = TRUE),
      type1_boot_empirical_cov = mean(p_boot_empirical_cov <= 0.05, na.rm = TRUE),
      mean_nboot_success = mean(nboot_success, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(original_null, by = "nsub")

  write.csv(all_results, file.path(resultdir, "r2c3_original_design_all_results.csv"),
            row.names = FALSE)
  write.csv(summary, file.path(resultdir, "r2c3_original_design_summary.csv"),
            row.names = FALSE)
  print(summary)
  invisible(summary)
}

if (tolower(Sys.getenv("RUN_R1C8_ONLY", "false")) %in% c("true", "1", "yes")) {
  run_r1c8_sensitivity()
  message("R1C8 sensitivity simulation completed.")
  quit(save = "no", status = 0)
}

if (tolower(Sys.getenv("RUN_R2C3_ONLY", "false")) %in% c("true", "1", "yes")) {
  run_r2c3_bootstrap_calibration()
  message("R2C3 bootstrap calibration simulation completed.")
  quit(save = "no", status = 0)
}

if (tolower(Sys.getenv("RUN_R2C3_ORIGINAL_ONLY", "false")) %in% c("true", "1", "yes")) {
  run_r2c3_subject_bootstrap_original_design()
  message("R2C3 original-design subject bootstrap simulation completed.")
  quit(save = "no", status = 0)
}

if (tolower(Sys.getenv("PLOT_R1C8_ONLY", "false")) %in% c("true", "1", "yes")) {
  plot_r1c8_noise_comparison()
  message("R1C8 comparison plot completed.")
  quit(save = "no", status = 0)
}

if (tolower(Sys.getenv("PLOT_R1C8_NOISE_DIST_ONLY", "false")) %in% c("true", "1", "yes")) {
  plot_r1c8_noise_distribution_comparison()
  message("R1C8 noise distribution comparison plot completed.")
  quit(save = "no", status = 0)
}


## -----------------------------------------------------------------------------
sce_results1 <- results_all1

for(sce in 1:nrow(sce_results1)){
  
  # Setting
  DifferenceType = sce_results1$DifferenceType[sce]
  Subcategory = sce_results1$Subcategory[sce]
  Within_correlation = sce_results1$Within_correlation[sce]
  nsub = sce_results1$nsub[sce]
  resultfile = sce_results1$resultfile[sce]
  nsim = simConfig$nsim

  # Track progress 
  print(resultfile)
  dir.create(resultfile, showWarnings = FALSE, recursive = TRUE)

  # Parameter setting based on type and scenarios
  ## Regression parameters
  beta <- case_when(
    # Null
    Subcategory == "Null"                ~ c(0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00), 
    # Modality difference
    Subcategory == "Second"              ~ c(0.00, 0.03, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00), 
    Subcategory == "Both"               ~ c(0.00, 0.03, 0.02, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00),
    # Group difference
    Subcategory == "Scale"               ~ c(0.00, 0.00, 0.00, 0.02, 0.00, 0.00, 0.00, 0.00, 0.00), 
    Subcategory == "Location"            ~ c(0.00, 0.00, 0.00, 0.00, 0.02, 0.00, 0.00, 0.00, 0.00),
    # Modality + Group interaction
    Subcategory == "Second_And_Scale"     ~ c(0.00, 0.03, 0.00, 0.02, 0.00, 0.00, 0.00, 0.00, 0.00), 
    Subcategory == "Both_And_Scale"      ~ c(0.00, 0.03, 0.02, 0.02, 0.00, 0.00, 0.00, 0.00, 0.00),
    Subcategory == "Second_And_Location"  ~ c(0.00, 0.03, 0.00, 0.00, 0.02, 0.00, 0.00, 0.00, 0.00),
    Subcategory == "Both_And_Location"   ~ c(0.00, 0.03, 0.02, 0.00, 0.02, 0.00, 0.00, 0.00, 0.00)
  )
  
  ## Correlation parameters
  between_rho = 0
  
  if(Within_correlation == "Independent"){
    within_rho = simConfig$within_rho_indep
  }else{
    within_rho = simConfig$within_rho_high
  }
  
  
  # Simulation under this scenario
  if (file.exists(file.path(resultfile, "results.rds"))) {
    result_dat = readRDS(file.path(resultfile, "results.rds"))
    allsimresult = readRDS(file.path(resultfile, "allsimresult.rds"))
  }else{
    
    set.seed(sce)
    mc.reset.stream()
    
    # Generate group
    group = delta_w(nsub, simConfig$prob)
    W = group$W
    delta_12 = group$delta_W12
    delta_22 = group$delta_W22

    start = Sys.time()
    
    if(length(existing_files <- list.files(resultfile, pattern = "^simResults_\\d+\\.rds$")) == 0){
      first_pass <- TRUE
    }else{
      first_pass <- FALSE
    }
    
    repeat {
      if (first_pass) {
        cat("First pass: running all simulations...\n")
        pbmclapply(1:nsim, function(sim){
          temp = one_sim(nsub = nsub, beta = beta, between_rho = between_rho, 
                         within_rho = within_rho, 
                     delta_22 = delta_22, delta_12 = delta_12, W = W, 
                     resultfile = resultfile, sim = sim)
          gc()
        }, mc.cores = 7, mc.set.seed = TRUE)
        first_pass <- FALSE
        
      } else {

        existing_files <- list.files(resultfile, pattern = "^simResults_\\d+\\.rds$")
        existing_ids <- as.integer(gsub("^simResults_(\\d+)\\.rds$", "\\1", existing_files))
        sim_ids <- 1:nsim
        incomplete_sims <- setdiff(sim_ids, existing_ids)

        cat(length(existing_files), "/ 500 simulations completed...\n")

        if (length(existing_files) >= simConfig$nsim) break

        pbmclapply(incomplete_sims, function(sim) {
          temp = one_sim(nsub = nsub, beta = beta, between_rho = between_rho, 
                         within_rho = within_rho, 
                     delta_22 = delta_22, delta_12 = delta_12, W = W, 
                     resultfile = resultfile, sim = sim)
          gc()
        }, mc.cores = 7, mc.set.seed = TRUE)
      }
    }
    
    time <- Sys.time() - start
    print("simulation done.")
    
    # reorganize the lists
    allsimresult = list()
    for(sim in 1:nsim){
      allsimresult[[sim]] = readRDS(paste0(resultfile, "/simResults_", sim, ".rds"))
    }
    saveRDS(allsimresult, file.path(resultfile, "allsimresult.rds"))
    
    result_dat = do.call(rbind, lapply(allsimresult, function(x) {
      df = data.frame(p_dempster = x$simmr$p_dempster,
                      p_pc = x$simmr$p_pc,
                      w1_scale = x$ugee1$w1_scale,
                      w1_location = x$ugee1$w1_location,
                      w1_joint = x$ugee1$w1_joint,
                      p3_second = x$ugee3$p3_second,
                      p3_both = x$ugee3$p3_both,
                      p3_scale = x$ugee3$p3_scale,
                      p3_location = x$ugee3$p3_location,
                      p3_second_scale = x$ugee3$p3_second_scale,
                      p3_second_location = x$ugee3$p3_second_location,
                      p3_both_scale = x$ugee3$p3_both_scale,
                      p3_both_location = x$ugee3$p3_both_location,
                      p3_joint = x$ugee3$p3_joint)
      
      df$beta_ugee1 = I(list(x$ugee1$theta1))
      df$beta_ugee3 = I(list(x$ugee3$theta3))
      df$Sigma1 = I(list(x$ugee1$sigma_theta1))
      df$Sigma3 = I(list(x$ugee3$sigma_theta3))

      return(df)
     }))
    
    saveRDS(result_dat, file.path(resultfile, "results.rds"))
    
    rm(allsimresult)
    
    print("Results organization done.")
  } # end of data organization

  
  sce_results1[sce, c("power_dempster", "power_pc", 
                     "power_ugee3_second", "power_ugee3_both", 
                     "power_ugee3_scale", "power_ugee3_location",
                     "power_ugee3_second_scale", "power_ugee3_second_location",
                     "power_ugee3_both_scale", "power_ugee3_both_location",
                     "power_ugee3_joint")] = 
    colMeans(result_dat[,c("p_dempster", "p_pc", "p3_second", "p3_both", 
                           "p3_scale", "p3_location",
                           "p3_second_scale", "p3_second_location", 
                           "p3_both_scale", "p3_both_location",
                           "p3_joint")] <= 0.05)
  
  sce_results1$power_ugee1_scale[sce] = mean(result_dat$w1_scale >= qchisq(0.95, df = 1))
  sce_results1$power_ugee1_location[sce] = mean(result_dat$w1_location >= qchisq(0.95, df = 1))
  sce_results1$power_ugee1_joint[sce] = mean(result_dat$w1_joint >= qchisq(0.95, df = 2))
  
  sce_results1$beta_ugee1[sce] = I(list(Reduce('+', result_dat$beta_ugee1) / nsim))
  sce_results1$beta_ugee3[sce] = I(list(Reduce('+', result_dat$beta_ugee3) / nsim))
  sce_results1$sigmabeta_ugee1[sce] = I(list(Reduce('+', result_dat$Sigma1) / nsim))
  sce_results1$sigmabeta_ugee3[sce] = I(list(Reduce('+', result_dat$Sigma3) / nsim))

  dir.create(resultfile, showWarnings = FALSE, recursive = TRUE)
  save.image(file.path(resultfile, "overall.RData"))

  gc()
}
# sce_results1
# saveRDS(sce_results1, file.path(resultdir13, "sce_results1.rds"))
stop()


## ----fig.height=5, fig.width=12-----------------------------------------------
# sce_results1 <- readRDS("./simulation/simresult9_final/sce_results1.rds")
# sce_results1 <- sce_results1 %>% filter(Within_correlation == "Independent")
# sce_results1 <- sce_results1 %>% filter(Within_correlation == "Moderate")

betadata <- sce_results1 %>%
  select(DifferenceType, Subcategory, nsub, beta_ugee1, beta_ugee3) %>%
  pivot_longer(
    cols = starts_with("beta_"),
    names_to = "label",
    values_to = "beta",
    names_prefix = "beta_"
  ) %>%
  mutate(
    # Map beta to correct positions depending on model type
    beta = map2(label, beta, ~{
      v <- rep(NA_real_, 5)
      if (.x == "ugee1") {
        # UGEE1 only has parameters 1, 4, 5
        v[c(1, 4, 5)] <- .y
      } else {
        # UGEE3 has parameters 1–5
        v[1:length(.y)] <- .y
      }
      v
    }),
    
    # Assign true_beta (always length 5)
    true_beta = case_when(
      Subcategory == "Null"                ~ I(list(rep(0, 5))),
      Subcategory == "Second"              ~ I(list(c(0,0.03,0,0,0))),
      Subcategory == "Both"                ~ I(list(c(0,0.03,0.02,0,0))),
      Subcategory == "Scale"               ~ I(list(c(0,0,0,0.02,0))),
      Subcategory == "Location"            ~ I(list(c(0,0,0,0,0.02))),
      Subcategory == "Second_And_Scale"    ~ I(list(c(0,0.03,0,0.02,0))),
      Subcategory == "Both_And_Scale"      ~ I(list(c(0,0.03,0.02,0.02,0))),
      Subcategory == "Second_And_Location" ~ I(list(c(0,0.03,0,0,0.02))),
      Subcategory == "Both_And_Location"   ~ I(list(c(0,0.03,0.02,0,0.02))),
      TRUE ~ I(list(rep(NA_real_, 5)))
    )
  ) %>%
  # Expand both beta and true_beta into 5 columns each
  unnest_wider(beta, names_sep = "_") %>%
  unnest_wider(true_beta, names_sep = "_") %>%
  # Rename columns nicely
  rename_with(~ paste0("beta_", seq_along(.x)), starts_with("beta_")) %>%
  rename_with(~ paste0("true_", seq_along(.x)), starts_with("true_beta_")) %>%
  mutate(
    bias_2  = beta_2 - true_2,
    bias_3  = beta_3 - true_3 - true_2,
    bias_4  = beta_4 - true_4,
    bias_5  = beta_5 - true_5
  )

bias_long <- betadata %>%
  pivot_longer(
    cols = starts_with("bias_"),
    names_to = "parameter",
    names_prefix = "bias_",
    values_to = "bias"
  ) %>%
  mutate(Subcategory = factor(Subcategory, 
                              levels = c("Null", "Second", "Both", "Scale",
                                         "Location", "Second_And_Scale", 
                                         "Both_And_Scale", "Second_And_Location",
                                         "Both_And_Location"),
                              labels = c("Null", "Second", "Both", "Scale",
                                         "Location", "Second + Scale", 
                                         "Both + Scale", "Second + Location",
                                         "Both + Location")),
         nsub_f = factor(nsub),
         parameter = factor(parameter, levels = c(2,3,4,5), 
                            labels = c("Modality 2 Coef", "Modality 3 Coef", 
                                       "Scale Coef", "Location Coef")))

p_bias1 <- ggplot(bias_long, aes(x = nsub_f, y = bias, color = label)) +
  geom_boxplot(na.rm = T) + 
  geom_abline(intercept = 0, slope = 0, color = "black", lty = "dashed", alpha = 0.7) +
  theme_bw() +
  facet_grid(parameter ~ Subcategory, scales = "free_y") + 
  labs(x = "Sample Size", y = "Bias", color = "Method") +
  scale_color_manual(
    values = c("ugee1" = "#E64B35", "ugee3" = "#4DBBD5"),
    labels = c("ugee1" = "UGEE-Uni", "ugee3" = "UGEE-Multi")
)
p_bias1


## -----------------------------------------------------------------------------
# ggsave("./simulation/simresult8_final/bias_indep_features.pdf", p_bias1, width = 15, height = 7, dpi = 600)


## -----------------------------------------------------------------------------
# I have checked that ugee1 and ugee3 returns exacly the same scale and location coef
# this table will only return the coef and resi of UGEE3
beta_table <- sce_results1 %>%
  mutate(
    # ---- True beta: 5 elements ----
    true_beta = case_when(
      Subcategory == "Null"                ~ I(list(rep(0, 5))),
      Subcategory == "Second"              ~ I(list(c(0,0.03,0.03,0,0))),
      Subcategory == "Both"                ~ I(list(c(0,0.03,0.05,0,0))),
      Subcategory == "Scale"               ~ I(list(c(0,0,0,0.02,0))),
      Subcategory == "Location"            ~ I(list(c(0,0,0,0,0.02))),
      Subcategory == "Second_And_Scale"    ~ I(list(c(0,0.03,0.03,0.02,0))),
      Subcategory == "Both_And_Scale"      ~ I(list(c(0,0.03,0.05,0.02,0))),
      Subcategory == "Second_And_Location" ~ I(list(c(0,0.03,0.03,0,0.02))),
      Subcategory == "Both_And_Location"   ~ I(list(c(0,0.03,0.05,0,0.02))),
      TRUE ~ I(list(rep(NA_real_, 5)))
    ),
    
    # ---- UGEE3: returns all 4 parameters (β2–β5) ----
    true_beta_ugee3 = map(true_beta, ~ .x[2:5]),
    beta_ugee3_trim = map(beta_ugee3, ~ .x[-1]),
    sigmabeta_ugee3_trim = map(sigmabeta_ugee3, ~ .x[-1]),
    bias_ugee3 = map2(beta_ugee3_trim, true_beta_ugee3, ~ round(.x - .y, 5)),
    resi_ugee3 = pmap(list(beta_ugee3_trim, sigmabeta_ugee3_trim, nsub),
                      ~ round((.x / .y) / sqrt(..3), 4))
  ) %>%
  select(Subcategory, nsub, bias_ugee3, resi_ugee3) %>%
  unnest_wider(bias_ugee3, names_sep = "_") %>%
  unnest_wider(resi_ugee3, names_sep = "_") %>%
  rename(
    bias_second_ugee3    = bias_ugee3_1,
    bias_both_ugee3      = bias_ugee3_2,
    bias_scale_ugee3     = bias_ugee3_3,
    bias_location_ugee3  = bias_ugee3_4,
    resi_second_ugee3    = resi_ugee3_1,
    resi_both_ugee3      = resi_ugee3_2,
    resi_scale_ugee3     = resi_ugee3_3,
    resi_location_ugee3  = resi_ugee3_4
  ) %>%
  mutate(Subcategory = factor(Subcategory, 
                              levels = c("Null", "Scale", "Location", "Second", "Both", "Second_And_Scale", "Second_And_Location",
                                                               "Both_And_Scale", "Both_And_Location"),
                              labels = c("Null", "Scale", "Location", "Second", "Both", "Second + Scale", "Second + Location",
                                                               "Both + Scale", "Both + Location"))) %>%
  arrange(Subcategory, nsub)
# write.csv(beta_table, "beta_bias_resi_independent.csv", row.names = FALSE)
# write.csv(beta_table, "beta_bias_resi_moderate.csv", row.names = FALSE)
tab <- xtable::xtable(beta_table,
              caption = "Bias and standardized effect sizes (RESI) for UGEE1 and UGEE3",
              label = "tab:bias_resi",
              digits = 4)


## ----eval=FALSE, include=FALSE, fig.height=5, fig.width=12--------------------
## 
## sce_results1 <- readRDS("./simulation/simresult9_final/sce_results1.rds")
## # sce_results1 <- sce_results1 %>% filter(Within_correlation == "Independent")
## sce_results1 <- sce_results1 %>% filter(Within_correlation == "Moderate")
## 
## 
## colnames(sce_results1)[c(9, 18)] <- c("power_ugee1_omnibus", "power_ugee3_omnibus")
## 
## subcat_levels <- c(
##   # Null
##   "Null",
##   # Modality
##   "Second", "Both",
##   # Group
##   "Scale", "Location",
##   # Modality + Group
##   "Second_And_Scale", "Second_And_Location",
##   "Both_And_Scale", "Both_And_Location"
## )
## 
## power_interest <- c("power_dempster", "power_pc",
##                     "power_ugee1_scale",
##                     "power_ugee1_location", "power_ugee1_omnibus",
##                     "power_ugee3_second", "power_ugee3_both",
##                     "power_ugee3_scale", "power_ugee3_location",
##                     "power_ugee3_second_scale", "power_ugee3_second_location",
##                     "power_ugee3_both_scale", "power_ugee3_both_location",
##                     "power_ugee3_omnibus")
## 
## # Transform results data frame
## plotdata <- sce_results1 %>% select(DifferenceType, Subcategory, nsub,
##                                    power_interest) %>%
##   # filter(nsub < 200) %>%
##   pivot_longer(., cols = starts_with("power_"),
##                names_to = "label",
##                values_to = "power",
##                names_prefix = "power_")
## 
## 
## summary_data <- plotdata %>%
##   group_by(nsub, DifferenceType, Subcategory, label) %>%
##   summarize(power = mean(power, na.rm = TRUE))
## # summary_data$label <- factor(
## #   summary_data$label,
## #   levels = c("dempster", "pc", "ugee1_scale","ugee1_location", "ugee3_main_scale",
## #              "ugee3_main_location", "ugee3_main", "ugee3_interaction"))
## summary_data$DifferenceType <- relevel(as.factor(summary_data$DifferenceType), ref = "Null")
## 
## 
## filtered_data <- summary_data %>%
##   mutate(Subcategory = factor(Subcategory, levels = subcat_levels)) %>%
##   filter((Subcategory == "Null") |
##          (Subcategory == "Second" & label %in% c("dempster", "pc", "ugee1_omnibus", "ugee3_second", "ugee3_omnibus")) |
##          (Subcategory == "Both" & label %in% c("dempster", "pc", "ugee1_omnibus", "ugee3_both","ugee3_omnibus")) |
##          (Subcategory == "Scale" & label %in% c("dempster", "pc", "ugee1_scale", "ugee1_omnibus",
##                                                  "ugee3_scale", "ugee3_omnibus")) |
##          (Subcategory == "Location" & label %in% c("dempster", "pc", "ugee1_location", "ugee1_omnibus",
##                                                  "ugee3_location", "ugee3_omnibus")) |
##          (Subcategory == "Second_And_Scale" & label %in% c("dempster", "pc", "ugee1_scale","ugee1_omnibus",
##                                                  "ugee3_second_scale", "ugee3_omnibus")) |
##          (Subcategory == "Second_And_Location" & label %in% c("dempster", "pc", "ugee1_location", "ugee1_omnibus",
##                                                  "ugee3_second_location", "ugee3_omnibus")) |
##          (Subcategory == "Both_And_Scale" & label %in% c("dempster", "pc", "ugee1_scale","ugee1_omnibus",
##                                                  "ugee3_both_scale", "ugee3_omnibus")) |
##          (Subcategory == "Both_And_Location" & label %in% c("dempster", "pc", "ugee1_location", "ugee1_omnibus",
##                                                  "ugee3_both_location","ugee3_omnibus")))
## 
## 
## 
## # 新的颜色和线型方案
## # 固定方法：实线，固定颜色
## # Omnibus vs Specific：同色系，不同线型
## 
## colors_logical <- c(
##   # 固定方法 - 实线，固定颜色
##   "dempster" = "#e41a1c",        # 红色
##   "pc" = "#ff7f00",              # 橙色
##   "ugee1_omnibus" = "#377eb8",   # 蓝色
##   "ugee3_omnibus" = "#4daf4a",   # 绿色
## 
##   # UGEE1方法组 - 蓝色系
##   "ugee1_scale" = "#377eb8",     # 同omnibus颜色
##   "ugee1_location" = "#377eb8",  # 同omnibus颜色
## 
##   # UGEE3方法组 - 绿色系
##   "ugee3_second" = "#4daf4a",    # 同omnibus颜色
##   "ugee3_both" = "#4daf4a",      # 同omnibus颜色
##   "ugee3_scale" = "#4daf4a",     # 同omnibus颜色
##   "ugee3_location" = "#4daf4a",  # 同omnibus颜色
## 
##   # UGEE3交互效应 - 紫色系
##   "ugee3_second_scale" = "#984ea3",     # 紫色
##   "ugee3_second_location" = "#984ea3",  # 紫色
##   "ugee3_both_scale" = "#984ea3",       # 紫色
##   "ugee3_both_location" = "#984ea3"     # 紫色
## )
## 
## linetypes_logical <- c(
##   # 固定方法 - 都是实线
##   "dempster" = "solid",
##   "pc" = "solid",
##   "ugee1_omnibus" = "solid",
##   "ugee3_omnibus" = "solid",
## 
##   # UGEE1 specific tests - 虚线/点线
##   "ugee1_scale" = "dashed",
##   "ugee1_location" = "dotted",
## 
##   # UGEE3 main effects - 虚线/点线
##   "ugee3_second" = "dashed",
##   "ugee3_both" = "dotted",
##   "ugee3_scale" = "dashed",
##   "ugee3_location" = "dotted",
## 
##   # UGEE3 interactions - 虚线/点线
##   "ugee3_second_scale" = "dashed",
##   "ugee3_second_location" = "dotted",
##   "ugee3_both_scale" = "dashed",
##   "ugee3_both_location" = "dotted"
## )
## 
## # 按颜色分组重新排序标签，让相同颜色的方法在一起显示
## label_names_grouped <- c(
##   # 红色组 - Dempster
##   "dempster" = "SiMMR-D",
## 
##   # 橙色组 - PC
##   "pc" = "SiMMR-PC",
## 
##   # 蓝色组 - UGEE1
##   "ugee1_omnibus" = "UGEE-Uni (Omnibus)",
##   "ugee1_scale" = "UGEE-Uni (Scale)",
##   "ugee1_location" = "UGEE-Uni (Location)",
## 
##   # 绿色组 - UGEE3
##   "ugee3_omnibus" = "UGEE-Multi (Omnibus)",
##   "ugee3_second" = "UGEE-Multi (Second)",
##   "ugee3_both" = "UGEE-Multi (Both)",
##   "ugee3_scale" = "UGEE-Multi (Scale)",
##   "ugee3_location" = "UGEE-Multi (Location)",
## 
##   # 紫色组 - UGEE3交互
##   "ugee3_second_scale" = "UGEE-Multi (Second+Scale)",
##   "ugee3_second_location" = "UGEE-Multi (Second+Location)",
##   "ugee3_both_scale" = "UGEE-Multi (Both+Scale)",
##   "ugee3_both_location" = "UGEE-Multi (Both+Location)"
## )
## 
## # 创建因子来控制图例顺序
## factor_levels <- c("dempster", "pc",
##                    "ugee1_omnibus", "ugee1_scale", "ugee1_location",
##                    "ugee3_omnibus", "ugee3_second", "ugee3_both", "ugee3_scale", "ugee3_location",
##                    "ugee3_second_scale", "ugee3_second_location", "ugee3_both_scale",
##                    "ugee3_both_location")
## 
## # 在数据处理部分添加因子转换
## filtered_data$label <- factor(filtered_data$label, levels = factor_levels)
## filtered_data$Subcategory <- gsub("_And_", " + ", filtered_data$Subcategory)
## filtered_data <- filtered_data %>%
##   mutate(
##     Subcategory = case_when(
##       # 对 Modality Difference 组
##       DifferenceType == "Modality" ~ factor(Subcategory,
##                                             levels = c("Second", "Both")),
##       # 对 Group Difference 组
##       DifferenceType == "Group" ~ factor(Subcategory,
##                                          levels = c("Scale", "Location")),
##       # 对 Modality + Group Difference 组（四个组合）
##       DifferenceType == "Modality + Group" ~ factor(Subcategory,
##                                                     levels = c("Second + Scale", "Second + Location",
##                                                                "Both + Scale", "Both + Location")),
##       TRUE ~ as.factor(Subcategory)
##     )
##   )
## 
## 
## # 重新绘制图形
## plotlist_logical <- list()
## type <- unique(sce_results1$DifferenceType)
## 
## for(i in 1:4){
##   type_i = type[i]
## 
##   if(i == 1){ # Type I Error Control
##     plotlist_logical[[i]] <- ggplot(
##       subset(filtered_data, DifferenceType == type_i),
##       aes(x = nsub, y = power, color = label, linetype = label)) +
##       geom_line(size = 0.8) +
##       geom_point(size = 1.5) +
##       geom_abline(intercept = 0.05, slope = 0, color = "black", lty = "dashed", alpha = 0.7) +
##       theme_bw() +
##       labs(
##         title = "(1) Type I Error Control",
##         y = "Type I Error Rate",
##         x = "Sample Size",
##         color = "Method",
##         linetype = "Method"
##       ) +
##       scale_x_continuous(breaks = c(50,75, 100, 150, 200)) +
##       # ylim(c(0, 0.1)) +
##       scale_color_manual(values = colors_logical, labels = label_names_grouped) +
##       scale_linetype_manual(values = linetypes_logical, labels = label_names_grouped) +
##       theme(
##         legend.position = "top",
##         legend.text = element_text(size = 11),
##         legend.title = element_text(size = 12, face = "bold"),
##         plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
##         axis.title = element_text(size = 12),
##         axis.text = element_text(size = 10),
##         legend.key.width = unit(1.2, "cm"),
##         legend.key.height = unit(0.4, "cm"),
##         legend.margin = margin(5,5,5,5),
##         legend.box.margin = margin(5,5,5,5),
##         legend.direction = "horizontal",
##         legend.box = "horizontal"
##       ) +
##       guides(
##         color = guide_legend(
##           nrow = 3,
##           byrow = FALSE,
##           override.aes = list(size = 1.5),
##           order = 1
##         ),
##         linetype = guide_legend(
##           nrow = 3,
##           byrow = FALSE,
##           order = 1
##         )
##       )
## 
##   } else {
##     # ✅ 这里的 filtered_data 已经包含了正确的 Subcategory 顺序
##     plotlist_logical[[i]] <- ggplot(
##       subset(filtered_data, DifferenceType == type_i),
##       aes(x = nsub, y = power, color = label, linetype = label)) +
##       geom_line(size = 0.8) +
##       geom_point(size = 1.2) +
##       theme_bw() +
##       facet_grid(~ Subcategory, scales = "free_x", space = "free_x") +
##       labs(
##         title = case_when(
##           i == 2 ~ "(2) Modality Effect",
##           i == 3 ~ "(3) Group Effect",
##           i == 4 ~ "(4) Modality + Group Effect"
##         ),
##         y = "Power",
##         x = "Sample Size",
##         color = "Method",
##         linetype = "Method"
##       ) +
##       scale_x_continuous(breaks = c(50, 75, 100, 150, 200)) +
##       scale_color_manual(values = colors_logical, labels = label_names_grouped) +
##       scale_linetype_manual(values = linetypes_logical, labels = label_names_grouped) +
##       theme(
##         legend.position = "none",
##         plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
##         axis.title = element_text(size = 12),
##         axis.text = element_text(size = 10),
##         strip.text = element_text(size = 11, face = "bold")
##       )
##   }
## }
## 
## final_plot_logical <- ggarrange(plotlist = plotlist_logical, ncol = 2, nrow = 2,
##                                common.legend = TRUE, legend = "top",
##                                labels = c("A", "B", "C", "D"), label.x = 0, label.y = 1,
##                                font.label = list(size = 14, face = "bold"))
## print(final_plot_logical)


## -----------------------------------------------------------------------------
# ggsave("./simulation/simresult9_final/power_4plots_corr.pdf", final_plot_logical, width = 15, height = 7, dpi = 600)


## ----eval=FALSE, include=FALSE------------------------------------------------
## sce_results2 <- results_all2
## 
## for(sce in 1:nrow(sce_results2)){
## 
##   # Setting
##   DifferenceType = sce_results2$DifferenceType[sce]
##   Subcategory = sce_results2$Subcategory[sce]
##   nsub = sce_results2$nsub[sce]
##   resultfile = sce_results2$resultfile[sce]
##   true_corr = sce_results2$True_Correlation[sce]
##   work_corr = sce_results2$Working_Correlation[sce]
##   nsim = simConfig$nsim
## 
##   # Track progress
##   print(resultfile)
##   dir.create(resultfile, showWarnings = FALSE, recursive = TRUE)
## 
##   # Parameter setting based on type and scenarios
##   ## Regression parameters
##   beta <- case_when(
##     # Modality × Group interaction
##     Subcategory == "Second_By_Scale"     ~ c(0.00, 0.01, 0.00, 0.01, 0.00, 0.01, 0.00, 0.00, 0.00),
##     Subcategory == "Second_By_Location"  ~ c(0.00, 0.01, 0.00, 0.00, 0.01, 0.00, 0.01, 0.00, 0.00),
##     Subcategory == "Both_By_Scale"      ~ c(0.00, 0.01, 0.01, 0.01, 0.00, 0.01, 0.00, 0.01, 0.00),
##     Subcategory == "Both_By_Location"   ~ c(0.00, 0.01, 0.01, 0.00, 0.01, 0.00, 0.01, 0.00, 0.01)
##   )
## 
##   ## Correlation parameters
##   if(true_corr == "Independent"){
##     between_rho = 0
##   }else if(true_corr == "Exchangeable_Low"){
##     between_rho = simConfig$between_rho_low
##   }else{
##     between_rho = simConfig$between_rho_high
##   }
##   within_rho = simConfig$within_rho_high
## 
##   # Simulation under this scenario
##   if (file.exists(file.path(resultfile, "results.rds"))) {
##     result_dat = readRDS(file.path(resultfile, "results.rds"))
##     allsimresult = readRDS(file.path(resultfile, "allsimresult.rds"))
##   }else{
## 
##     set.seed(sce)
##     mc.reset.stream()
## 
##     # Generate group
##     group = delta_w(nsub, simConfig$prob)
##     W = group$W
##     delta_12 = group$delta_W12
##     delta_22 = group$delta_W22
## 
##     start = Sys.time()
## 
##     if(length(existing_files <- list.files(resultfile, pattern = "^simResults_\\d+\\.rds$")) == 0){
##       first_pass <- TRUE
##     }else{
##       first_pass <- FALSE
##     }
## 
##     repeat {
##       if (first_pass) {
##         cat("First pass: running all simulations...\n")
##         pbmclapply(1:nsim, function(sim){
##           temp = one_sim(nsub = nsub, beta = beta, between_rho = between_rho,
##                          within_rho =  within_rho,
##                      delta_22 = delta_22, delta_12 = delta_12, W = W,
##                      Working_Correlation = work_corr,
##                      resultfile = resultfile, sim = sim)
##         }, mc.cores = 7, mc.set.seed = TRUE)
##         first_pass <- FALSE
## 
##       } else {
## 
##         existing_files <- list.files(resultfile, pattern = "^simResults_\\d+\\.rds$")
##         existing_ids <- as.integer(gsub("^simResults_(\\d+)\\.rds$", "\\1", existing_files))
##         sim_ids <- 1:nsim
##         incomplete_sims <- setdiff(sim_ids, existing_ids)
## 
##         cat(length(existing_files), "/ 500 simulations completed...\n")
## 
##         if (length(existing_files) >= 500) break
## 
##         pbmclapply(incomplete_sims, function(sim) {
##           temp = one_sim(nsub = nsub, beta = beta, between_rho = between_rho,
##                          within_rho =  within_rho,
##                      delta_22 = delta_22, delta_12 = delta_12, W = W,
##                      Working_Correlation = work_corr,
##                      resultfile = resultfile, sim = sim)
##         }, mc.cores = 7, mc.set.seed = TRUE)
##       }
##     }
## 
##     end <- Sys.time()
##     time <- end - start
##     print("simulation done.")
## 
##     # reorganize the lists
##     allsimresult = list()
##     for(sim in 1:nsim){
##       allsimresult[[sim]] = readRDS(paste0(resultfile, "/simResults_", sim, ".rds"))
##     }
##     saveRDS(allsimresult, file.path(resultfile, "allsimresult.rds"))
## 
##     result_dat = do.call(rbind, lapply(allsimresult, function(x) {
##       df = data.frame(w1_scale = x$ugee1$w1_scale,
##                       w1_location = x$ugee1$w1_location,
##                       w1_joint = x$ugee1$w1_joint,
##                       p3_second_scale = x$ugee3$p3_second_scale,
##                       p3_second_location = x$ugee3$p3_second_location,
##                       p3_both_scale = x$ugee3$p3_both_scale,
##                       p3_both_location = x$ugee3$p3_both_location,
##                       p3_joint = x$ugee3$p3_joint)
## 
##       df$beta_ugee1 = I(list(x$ugee1$theta1))
##       df$beta_ugee3 = I(list(x$ugee3$theta3))
##       df$sigma1 = I(list(x$ugee1$sigma_theta1))
##       df$sigma3 = I(list(x$ugee3$sigma_theta3))
##       df$Sigma1 = I(list(x$ugee1$Sigma_theta1))
##       df$Sigma3 = I(list(x$ugee3$Sigma_theta3))
## 
##       return(df)
##      }))
## 
##     saveRDS(result_dat, file.path(resultfile, "results.rds"))
## 
##     rm(allsimresult)
## 
##     print("Results organization done.")
##   } # end of data organization
## 
## 
##   sce_results2[sce, c("power_ugee3_second_scale", "power_ugee3_second_location",
##                      "power_ugee3_both_scale", "power_ugee3_both_location",
##                      "power_ugee3_joint")] =
##     colMeans(result_dat[,c("p3_second_scale", "p3_second_location",
##                            "p3_both_scale", "p3_both_location",
##                            "p3_joint")] <= 0.05)
## 
##   sce_results2$power_ugee1_scale[sce] = mean(result_dat$w1_scale >= qchisq(0.95, df = 1))
##   sce_results2$power_ugee1_location[sce] = mean(result_dat$w1_location >= qchisq(0.95, df = 1))
##   sce_results2$power_ugee1_joint[sce] = mean(result_dat$w1_joint >= qchisq(0.95, df = 2))
## 
##   sce_results2$beta_ugee1[sce] = I(list(Reduce('+', result_dat$beta_ugee1) / nsim))
##   sce_results2$beta_ugee3[sce] = I(list(Reduce('+', result_dat$beta_ugee3) / nsim))
##   sce_results2$sigmabeta_ugee1[sce] = I(list(Reduce('+', result_dat$sigma1) / nsim))
##   sce_results2$sigmabeta_ugee3[sce] = I(list(Reduce('+', result_dat$sigma3) / nsim))
##   sce_results2$Sigmabeta_ugee1[sce] = I(list(Reduce('+', result_dat$Sigma1) / nsim))
##   sce_results2$Sigmabeta_ugee3[sce] = I(list(Reduce('+', result_dat$Sigma3) / nsim))
## 
##   dir.create(resultfile, showWarnings=FALSE, recursive = TRUE)
##   save.image(file.path(resultfile, "overall.RData"))
## 
##   gc()
## }
## 
## sce_results2
## # saveRDS(sce_results2, file.path(resultdir13, "sce_results2.rds"))
## stop()


## ----fig.height=8, fig.width=12-----------------------------------------------
# Transform results data frame
# sce_results2 <- readRDS("./simulation/simresult9_final/sce_results2.rds")
colnames(sce_results2)[c(8,13)] <- c("power_ugee1_omnibus", "power_ugee3_omnibus")
plotdata <- sce_results2 %>% select(DifferenceType, Subcategory, nsub, 
                                    Working_Correlation, True_Correlation,
                                   power_ugee1_scale,power_ugee1_location, power_ugee1_omnibus,
                                   power_ugee3_second_scale, power_ugee3_second_location,
                                   power_ugee3_both_scale, power_ugee3_both_location,
                                   power_ugee3_omnibus) %>%
  pivot_longer(., cols = starts_with("power_"), 
               names_to = "label", 
               values_to = "power",
               names_prefix = "power_")

plotdata_filtered <- plotdata %>%
  dplyr::filter(
    (Subcategory == "Both_By_Scale" & label %in% c("ugee1_omnibus", "ugee3_omnibus", "ugee1_scale", "ugee3_both_scale")) |
    (Subcategory == "Both_By_Location" & label %in% c("ugee1_omnibus", "ugee3_omnibus", "ugee1_location", "ugee3_both_location")) | 
      (Subcategory == "Second_By_Scale" & label %in% c("ugee1_omnibus", "ugee3_omnibus", "ugee1_scale", "ugee3_both_scale")) |
      (Subcategory == "Second_By_Location" & label %in% c("ugee1_omnibus", "ugee3_omnibus", "ugee1_location", "ugee3_both_location"))
  )

plotdata_filtered$label <- factor(plotdata_filtered$label, levels = factor_levels)
plotdata_filtered$Subcategory <- gsub("_By_", "*", plotdata_filtered$Subcategory)
plotdata_filtered <- plotdata_filtered %>% 
  mutate(Subcategory = factor(Subcategory, levels = c("Second*Scale", "Second*Location",
                                                      "Both*Scale", "Both*Location"),
                              labels = c("Second * Scale", "Second * Location",
                                                      "Both * Scale", "Both * Location")))

label_names_grouped <- c(
  
  # 蓝色组 - UGEE1
  "ugee1_omnibus" = "UGEE-Uni (Omnibus)", 
  "ugee1_scale" = "UGEE-Uni (Scale)",
  "ugee1_location" = "UGEE-Uni (Location)",
  
  # 绿色组 - UGEE3
  "ugee3_omnibus" = "UGEE-Multi (Omnibus)",
  "ugee3_second" = "UGEE-Multi (Second)",
  "ugee3_both" = "UGEE-Multi (Both)", 
  "ugee3_scale" = "UGEE-Multi (Scale)",
  "ugee3_location" = "UGEE-Multi (Location)",
  
  # 紫色组 - UGEE3交互
  "ugee3_second_scale" = "UGEE-Multi (Second*Scale)",
  "ugee3_second_location" = "UGEE-Multi (Second*Location)",
  "ugee3_both_scale" = "UGEE-Multi (Both*Scale)", 
  "ugee3_both_location" = "UGEE-Multi (Both*Location)"
)

# plotlist <- list()
# type <- unique(plotdata_filtered$Subcategory)
# 
# for(i in 1:4){
#   type_i = type[i]
#   
#   plotlist[[i]] <- ggplot(plotdata_filtered %>% filter(Subcategory == type_i), 
#          aes(x = nsub, y = power, color = label, linetype = label)) +
#     geom_line(size = 0.8) +
#       geom_point(size = 1.2) +
#     facet_grid(
#       True_Correlation ~ Working_Correlation,
#       labeller = labeller(
#          True_Correlation = as_labeller(c(
#         "Independent"        = "Independent",
#         "Exchangeable_Low"   = "Moderate",
#         "Exchangeable_High"  = "High"
#       ), label_parsed)
#       )
#     ) +
#     theme_bw() +
#     labs(
#       title = case_when(
#           i == 1 ~ "Both x Scale",
#           i == 2 ~ "Both x Location"
#         ), 
#       y = "Power",
#       x = "Sample Size",
#       color = "Method",
#       linetype = "Method"
#     ) +
#     scale_x_continuous(breaks = c(50, 100, 150, 200)) +
#     scale_color_manual(values = colors_logical, labels = label_names_grouped) +
#     scale_linetype_manual(values = linetypes_logical, labels = label_names_grouped) +
#       theme(
#         legend.position = "top",
#         plot.title = element_text(size = 12, face = "bold", hjust = 0.5), # 增大标题
#         axis.title = element_text(size = 12),         # 增大坐标轴标题
#         axis.text = element_text(size = 10),          # 增大坐标轴文字
#         strip.text = element_text(size = 11, face = "bold"), # 增大分面标签
#         legend.title = element_text(size = 12, face = "bold"),
#         legend.text = element_text(size = 11)
#       ) +
#       guides(
#         color = guide_legend(
#           nrow = 2,
#           byrow = FALSE,
#           override.aes = list(size = 1.5),
#           order = 1
#         ),
#         linetype = guide_legend(
#           nrow = 2,
#           byrow = FALSE,
#           order = 1
#         )
#       )
# }
# 
# final_plot_logical2 <- ggarrange(plotlist = plotlist, ncol = 4, nrow = 1, 
#                                legend = "top",
#                                labels = "(5)", label.x = 0, label.y = 1,
#                                font.label = list(size = 14, face = "bold")) 
# 
# print(final_plot_logical2)

ggplot(plotdata_filtered, aes(x = nsub, y = power, color = label, linetype = label)) + 
  geom_line(size = 0.8) +
  geom_point(size = 1.5) +
  facet_grid(
      True_Correlation ~ Subcategory + Working_Correlation,
      labeller = labeller(
         True_Correlation = as_labeller(c(
        "Independent"        = "bold('Independent')",
        "Exchangeable_Low"   = "bold('Moderate')",
        "Exchangeable_High"  = "bold('High')"
      ), label_parsed)
      )
    ) + 
  theme_bw() + 
  labs(
      title = "Modality x Group Effect", 
      y = "Power",
      x = "Sample Size",
      color = "Method",
      linetype = "Method"
    ) +
    scale_x_continuous(breaks = c(50, 75, 100, 150, 200)) +
    scale_color_manual(values = colors_logical, labels = label_names_grouped) +
    scale_linetype_manual(values = linetypes_logical, labels = label_names_grouped) +
      theme(
        legend.position = "top",
        plot.title = element_text(size = 12, face = "bold", hjust = 0.5), # 增大标题
        axis.title = element_text(size = 12),         # 增大坐标轴标题
        axis.text = element_text(size = 10),          # 增大坐标轴文字
        strip.text = element_text(size = 11, face = "bold"), # 增大分面标签
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 11)
      )

# ggsave("./simulation/simresult9_final/power_1plots.pdf", width = 15, height = 7, dpi = 600)


## -----------------------------------------------------------------------------
source("functions_UGEE3.R")

nsub <- 200

# set within rho to be 0.8
# when between rho is 0
residual_mats2 = mat_res(nsub, mu_d = simConfig$mu_d, se_d = simConfig$se_d, 
                           within_rho = 0.8, 
                           between_rho = 0, pdim = simConfig$pdim)
mat0 <- residual_mats2$distance_list_ori
temp1 <- distcor(as.matrix(mat0[[1]]), as.matrix(mat0[[2]])) 
temp2 <- distcor(as.matrix(mat0[[1]]), as.matrix(mat0[[3]])) 
temp3 <- distcor(as.matrix(mat0[[2]]), as.matrix(mat0[[3]]))
mean(temp1, temp2, temp3)

# when between rho is 0.2
residual_mats2 = mat_res(nsub, mu_d = simConfig$mu_d, se_d = simConfig$se_d, 
                           within_rho = 0.8, 
                           between_rho = 0.2, pdim = simConfig$pdim)
mat2 <- residual_mats2$distance_list_ori
temp1 <- distcor(as.matrix(mat2[[1]]), as.matrix(mat2[[2]]))
temp2 <- distcor(as.matrix(mat2[[1]]), as.matrix(mat2[[3]])) 
temp3 <- distcor(as.matrix(mat2[[2]]), as.matrix(mat2[[3]]))
mean(temp1, temp2, temp3)

# when between rho is 0.8
residual_mats8 = mat_res(nsub, mu_d = simConfig$mu_d, se_d = simConfig$se_d, 
                           within_rho = 0.8, 
                           between_rho = 0.8, pdim = simConfig$pdim)
mat8 <- residual_mats8$distance_list_ori
temp1 <- distcor(as.matrix(mat8[[1]]), as.matrix(mat8[[2]])) 
temp2 <- distcor(as.matrix(mat8[[1]]), as.matrix(mat8[[3]])) 
temp3 <- distcor(as.matrix(mat8[[2]]), as.matrix(mat8[[3]]))
mean(temp1, temp2, temp3)


## -----------------------------------------------------------------------------
# sce_results2 <- readRDS("./simulation/simresult9_final/sce_results2.rds")

# es_data <- sce_results2 %>% 
#   filter(Subcategory %in% c("Second_By_Scale", "Second_By_Location") & 
#            True_Correlation == "Independent" & 
#            Working_Correlation == "Independent" & nsub == 200) %>%
#   select(Subcategory, beta_ugee1, beta_ugee3, Sigmabeta_ugee1, Sigmabeta_ugee3) %>%
#   mutate(
#     beta_ugee1_trim = map(beta_ugee1, ~ .x[-1]),
#     beta_ugee3_trim = map(beta_ugee3, ~ .x[-1]),
#     sigmabeta_ugee1_trim = map(sigmabeta_ugee1, ~ .x[-1]),
#     sigmabeta_ugee3_trim = map(sigmabeta_ugee3, ~ .x[-1]),
#     resi_ugee3 = pmap(list(beta_ugee3_trim, sigmabeta_ugee3_trim, nsub),
#                       ~ round((.x / .y) / sqrt(..3), 4))
#   )


# Compute required sample size to reach a target overall effect size
n_required_effect <- function(delta, Vc, n0, kappa_target) {

  # --- Current overall effect size (kappa_0)
  S <- as.numeric(crossprod(delta, solve(Vc, delta))) 
  kappa0 <- sqrt(S)

  # --- Required sample size for target effect size
  n_req <- n0 * (kappa_target / kappa0)^2

  # --- Return results
  out <- list(
    n_required = n_req,
    kappa0 = kappa0,
    S = S
  )
  return(out)
}

sample_sce2 <- sce_results2 %>% 
  filter(Subcategory %in% c("Second_By_Scale", "Second_By_Location") & 
           nsub == 200 & True_Correlation == "Independent" & Working_Correlation == "Independent")
# UGEE1 (second*scale)
n_required_effect(delta = sample_sce2$beta_ugee1[[1]][2:3], 
                  Vc = sample_sce2$Sigmabeta_ugee1[[1]][2:3, 2:3], n0 = 200, 
                  kappa_target = 3)
# UGEE3 (second*scale)
n_required_effect(delta = sample_sce2$beta_ugee3[[1]][2:9], 
                  Vc = sample_sce2$Sigmabeta_ugee3[[1]][2:9, 2:9], n0 = 200, 
                  kappa_target = 3)

# UGEE1 (second*location)
n_required_effect(delta = sample_sce2$beta_ugee1[[2]][2:3], 
                  Vc = sample_sce2$Sigmabeta_ugee1[[2]][2:3, 2:3], n0 = 200, 
                  kappa_target = 5)
# UGEE3 (second*location)
n_required_effect(delta = sample_sce2$beta_ugee3[[2]][2:9], 
                  Vc = sample_sce2$Sigmabeta_ugee3[[2]][2:9, 2:9], n0 = 200, 
                  kappa_target = 5)


## -----------------------------------------------------------------------------
power_before <- sce_results2 %>% 
  filter(Subcategory == "Both_By_Location" & nsub == 200 & 
           Working_Correlation == "Exchangeable" & 
           True_Correlation == "Independent") %>% 
  select(power_ugee3_both_location)
power_after <- sce_results2 %>% 
  filter(Subcategory == "Both_By_Location" & nsub == 200 & 
           Working_Correlation == "Exchangeable" & 
           True_Correlation == "Exchangeable_High") %>% 
  select(power_ugee3_both_location)
power_before
power_after
(power_after - power_before)/power_before
