#!/usr/bin/env Rscript
# Re-runs the Within_correlation == "Independent" branch of the main
# simulation (Figure 1 / Table S2) after fixing the bias-correction
# coefficient bug in mat_res() (functions_UGEE3.R): (2*se_d^2)^(m/2) should
# be (4*se_d^2)^(m/2). This branch (within_rho=0, between_rho=0) is exactly
# the one that triggers the closed-form c_p computation affected by the bug.
# The Moderate (within_rho=0.8) branch is untouched -- it uses a Monte Carlo
# c_p estimate, not the closed form, and is unaffected.

suppressPackageStartupMessages({
  library(purrr); library(pbmcapply); library(Rcpp)
  library(MASS); library(ggplot2); library(forcats)
  library(parallel)
  library(SiMMR); library(dplyr); library(tidyr)
  library(ggpubr); library(grid); library(patchwork); library(Matrix)
  library(dcortools); library(tibble)
})

project_dir <- normalizePath(getwd())
setwd(project_dir)
source("functions_UGEE3.R")

cpp_files <- c("ABCD/ugee1_general_V3.cpp", "ABCD/ugee3_general_V3.cpp",
              "UGEE1 Test/chisq_stat.cpp")
cache_dir <- "rcpp_cache"
for (cpp in cpp_files) {
  cpp_basename <- tools::file_path_sans_ext(basename(cpp))
  so_file <- file.path(cache_dir, paste0(cpp_basename, .Platform$dynlib.ext))
  if (file.exists(so_file)) dyn.load(so_file) else sourceCpp(cpp, cacheDir = cache_dir)
}

resultdir13 <- file.path(project_dir, "simulation", "simresult9_final")

simConfig <- list(
  mu_d = 0, se_d = 0.2,
  within_rho_indep = 0, within_rho_high = 0.8,
  pdim = 4, ndist = 3,
  nsub = c(50, 75, 100, 150, 200),
  prob = 0.5,
  nsim = 500,
  ncores = 7,
  nperm = 100
)

scenarios1 <- tibble(
  DifferenceType = c("Null", rep("Modality", 2), rep("Group", 2), rep("Modality_And_Group", 4)),
  Subcategory = c("Null", "Second", "Both", "Scale", "Location",
                 "Second_And_Scale", "Both_And_Scale",
                 "Second_And_Location", "Both_And_Location")
) %>%
  expand_grid(Within_correlation = c("Independent", "Moderate")) %>%
  filter(Within_correlation == "Independent")

results_all1 <- expand_grid(scenarios1, nsub = simConfig$nsub) %>%
  mutate(
    power_dempster = NA, power_pc = NA,
    power_ugee1_scale = NA, power_ugee1_location = NA, power_ugee1_joint = NA,
    power_ugee3_second = NA, power_ugee3_both = NA,
    power_ugee3_scale = NA, power_ugee3_location = NA,
    power_ugee3_second_scale = NA, power_ugee3_second_location = NA,
    power_ugee3_both_scale = NA, power_ugee3_both_location = NA,
    power_ugee3_joint = NA,
    beta_ugee1 = NA, beta_ugee3 = NA,
    sigmabeta_ugee1 = NA, sigmabeta_ugee3 = NA
  ) %>%
  mutate(resultfile = file.path(resultdir13, DifferenceType, Subcategory,
                                Within_correlation, paste0("nsub", nsub))) %>%
  distinct() %>%
  as.data.frame() %>%
  arrange(nsub)

message("Rows to re-run (Independent branch): ", nrow(results_all1))

sce_results1 <- results_all1
between_rho <- 0
within_rho <- simConfig$within_rho_indep

for (sce in seq_len(nrow(sce_results1))) {
  DifferenceType <- sce_results1$DifferenceType[sce]
  Subcategory <- sce_results1$Subcategory[sce]
  nsub <- sce_results1$nsub[sce]
  resultfile <- sce_results1$resultfile[sce]
  nsim <- simConfig$nsim

  message(sprintf("[%d/%d] %s / %s / nsub=%d", sce, nrow(sce_results1),
                  DifferenceType, Subcategory, nsub))

  # Clear stale (pre-fix) cached results for this combination so they are
  # recomputed with the corrected c_p, rather than silently reused.
  if (dir.exists(resultfile)) {
    unlink(list.files(resultfile, pattern = "^simResults_\\d+\\.rds$", full.names = TRUE))
    unlink(file.path(resultfile, "results.rds"))
    unlink(file.path(resultfile, "allsimresult.rds"))
    unlink(file.path(resultfile, "overall.RData"))
  }
  dir.create(resultfile, showWarnings = FALSE, recursive = TRUE)

  beta <- case_when(
    Subcategory == "Null"                ~ c(0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00),
    Subcategory == "Second"              ~ c(0.00, 0.03, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00),
    Subcategory == "Both"                ~ c(0.00, 0.03, 0.02, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00),
    Subcategory == "Scale"               ~ c(0.00, 0.00, 0.00, 0.02, 0.00, 0.00, 0.00, 0.00, 0.00),
    Subcategory == "Location"            ~ c(0.00, 0.00, 0.00, 0.00, 0.02, 0.00, 0.00, 0.00, 0.00),
    Subcategory == "Second_And_Scale"    ~ c(0.00, 0.03, 0.00, 0.02, 0.00, 0.00, 0.00, 0.00, 0.00),
    Subcategory == "Both_And_Scale"      ~ c(0.00, 0.03, 0.02, 0.02, 0.00, 0.00, 0.00, 0.00, 0.00),
    Subcategory == "Second_And_Location" ~ c(0.00, 0.03, 0.00, 0.00, 0.02, 0.00, 0.00, 0.00, 0.00),
    Subcategory == "Both_And_Location"   ~ c(0.00, 0.03, 0.02, 0.00, 0.02, 0.00, 0.00, 0.00, 0.00)
  )

  set.seed(sce)
  group <- delta_w(nsub, simConfig$prob)
  W <- group$W
  delta_12 <- group$delta_W12
  delta_22 <- group$delta_W22

  pbmclapply(1:nsim, function(sim) {
    temp <- one_sim(nsub = nsub, beta = beta, between_rho = between_rho,
                    within_rho = within_rho,
                    delta_22 = delta_22, delta_12 = delta_12, W = W,
                    resultfile = resultfile, sim = sim)
    gc()
  }, mc.cores = simConfig$ncores, mc.set.seed = TRUE)

  allsimresult <- list()
  for (sim in 1:nsim) {
    allsimresult[[sim]] <- readRDS(paste0(resultfile, "/simResults_", sim, ".rds"))
  }
  saveRDS(allsimresult, file.path(resultfile, "allsimresult.rds"))

  result_dat <- do.call(rbind, lapply(allsimresult, function(x) {
    df <- data.frame(p_dempster = x$simmr$p_dempster,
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
    df$beta_ugee1 <- I(list(x$ugee1$theta1))
    df$beta_ugee3 <- I(list(x$ugee3$theta3))
    df$Sigma1 <- I(list(x$ugee1$sigma_theta1))
    df$Sigma3 <- I(list(x$ugee3$sigma_theta3))
    df
  }))
  saveRDS(result_dat, file.path(resultfile, "results.rds"))
  rm(allsimresult)

  sce_results1[sce, c("power_dempster", "power_pc",
                      "power_ugee3_second", "power_ugee3_both",
                      "power_ugee3_scale", "power_ugee3_location",
                      "power_ugee3_second_scale", "power_ugee3_second_location",
                      "power_ugee3_both_scale", "power_ugee3_both_location",
                      "power_ugee3_joint")] <-
    colMeans(result_dat[, c("p_dempster", "p_pc", "p3_second", "p3_both",
                            "p3_scale", "p3_location",
                            "p3_second_scale", "p3_second_location",
                            "p3_both_scale", "p3_both_location",
                            "p3_joint")] <= 0.05)

  sce_results1$power_ugee1_scale[sce] <- mean(result_dat$w1_scale >= qchisq(0.95, df = 1))
  sce_results1$power_ugee1_location[sce] <- mean(result_dat$w1_location >= qchisq(0.95, df = 1))
  sce_results1$power_ugee1_joint[sce] <- mean(result_dat$w1_joint >= qchisq(0.95, df = 2))

  sce_results1$beta_ugee1[sce] <- I(list(Reduce('+', result_dat$beta_ugee1) / nsim))
  sce_results1$beta_ugee3[sce] <- I(list(Reduce('+', result_dat$beta_ugee3) / nsim))
  sce_results1$sigmabeta_ugee1[sce] <- I(list(Reduce('+', result_dat$Sigma1) / nsim))
  sce_results1$sigmabeta_ugee3[sce] <- I(list(Reduce('+', result_dat$Sigma3) / nsim))

  save.image(file.path(resultfile, "overall.RData"))
  gc()
}

saveRDS(sce_results1, file.path(resultdir13, "sce_results1_independent_refixed.rds"))
message("Done. Saved sce_results1_independent_refixed.rds (", nrow(sce_results1), " rows).")
