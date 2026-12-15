#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(CovBat)
  library(Rcpp)
  library(dplyr)
  library(magrittr)
  library(dcortools)
})

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

script_args <- commandArgs(trailingOnly = FALSE)
script_file_arg <- grep("^--file=", script_args, value = TRUE)
script_file <- if (length(script_file_arg) > 0) {
  sub("^--file=", "", script_file_arg[[1]])
} else {
  file.path(getwd(), "covbat_analyses", "run_covbat_analyses.R")
}

project_dir <- normalizePath(getwd())
abcd_dir <- file.path(project_dir, "ABCD")
output_dir <- file.path(project_dir, "covbat_analyses", "outputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

force_covbat <- identical(Sys.getenv("FORCE_COVBAT"), "TRUE")
force_ugee <- identical(Sys.getenv("FORCE_UGEE"), "TRUE")

message("Project directory: ", project_dir)
message("ABCD directory: ", abcd_dir)
message("Output directory: ", output_dir)

setwd(abcd_dir)
load("ABCD_datasets.RData")
sourceCpp("ugee1_general_V3.cpp", showOutput = FALSE)
sourceCpp("ugee3_general_V3.cpp", showOutput = FALSE)

options(digits = 4)

# Match the original ABCD analysis sample.
idd_scz_ids <- cc_abcd_s %>%
  filter(dx %in% c("IDD", "SCZ")) %>%
  pull(src_subject_id)
cc_abcd_aseg <- cc_abcd_aseg %>% filter(!(src_subject_id %in% idd_scz_ids))
cc_abcd_s <- cc_abcd_s %>% filter(!(src_subject_id %in% idd_scz_ids))

get_p <- function(model, terms, ndigit = 3) {
  waldstat <- t(model$theta[terms]) %*%
    solve(model$Sigma_theta[terms, terms]) %*%
    model$theta[terms]
  overall <- round(1 - pchisq(waldstat, df = length(terms)), ndigit)
  individual <- sapply(terms, function(i) {
    round(
      1 - pchisq(
        t(model$theta[i]) %*%
          solve(model$Sigma_theta[i, i]) %*%
          model$theta[i],
        df = 1
      ),
      ndigit
    )
  })
  list(overall = overall, individual = individual)
}

get_scaled_features <- function(df, feature_prefix,
                                scale_modality = TRUE,
                                center_modality = TRUE) {
  df %>%
    select(contains(feature_prefix, ignore.case = FALSE)) %>%
    scale(center = center_modality, scale = scale_modality)
}

get_distance <- function(x, ids) {
  dist_mat <- dist(x, method = "euclidean") %>% as.matrix()
  rownames(dist_mat) <- colnames(dist_mat) <- ids
  dist_mat
}

prepare_covariates <- function(ids) {
  cc_abcd_s %>%
    filter(src_subject_id %in% ids) %>%
    select(src_subject_id, dx, BMI, handedness,
           nihtbx_totalcomp_fc, cbcl_scr_syn_totprob_t) %>%
    mutate(
      dx_f = factor(dx, levels = c("CN", "ASD",
                                   "Other Developmental", "Other Psychiatric")),
      dx_bin = ifelse(dx == "CN", "CN", "Disorder"),
      dx_bin_f = factor(dx_bin, levels = c("CN", "Disorder")),
      BMI = as.numeric(scale(BMI, scale = TRUE, center = TRUE)),
      handedness = as.integer(factor(handedness)),
      nihtbx_totalcomp_fc = as.numeric(scale(nihtbx_totalcomp_fc,
                                             scale = TRUE,
                                             center = TRUE)),
      cbcl_scr_syn_totprob_t = as.numeric(scale(cbcl_scr_syn_totprob_t,
                                                scale = TRUE,
                                                center = TRUE))
    )
}

harmonize_feature_matrix_covbat <- function(x, site, mod, modality_name) {
  message("Running CovBat for ", modality_name, " (",
          ncol(x), " features, ", nrow(x), " subjects)")
  out <- covbat(
    dat = t(x),
    bat = site,
    mod = mod,
    percent.var = 0.95,
    mean.only = FALSE,
    std.var = TRUE,
    eb = TRUE,
    parametric = TRUE,
    score.eb = FALSE,
    score.parametric = TRUE,
    verbose = TRUE
  )
  t(out$dat.covbat)
}

build_covbat_sample_data <- function() {
  ids <- cc_abcd_s$src_subject_id
  s_sample <- prepare_covariates(ids)
  site <- cc_abcd_s$site

  # Preserve diagnosis and downstream covariates during harmonization.
  mod <- model.matrix(
    ~ dx_f + BMI + handedness + nihtbx_totalcomp_fc + cbcl_scr_syn_totprob_t,
    data = s_sample
  )

  ct <- get_scaled_features(cc_abcd_s, "CT")
  sa <- get_scaled_features(cc_abcd_s, "SA")
  fc <- get_scaled_features(cc_abcd_aseg, "rsfmri")

  # CovBat is applied to the feature matrix before distance construction.
  # We harmonize CT, SA, and FC feature matrices separately because they are
  # distinct feature spaces; UGEE then uses the modality-specific distances.
  ct_covbat <- harmonize_feature_matrix_covbat(ct, site, mod, "CT")
  sa_covbat <- harmonize_feature_matrix_covbat(sa, site, mod, "SA")
  fc_covbat <- harmonize_feature_matrix_covbat(fc, site, mod, "FC")

  ct_dist <- get_distance(ct_covbat, ids)
  sa_dist <- get_distance(sa_covbat, ids)
  fc_dist <- get_distance(fc_covbat, ids)

  D <- list(as.matrix(ct_dist), as.matrix(sa_dist), as.matrix(fc_dist))
  D_mean <- Reduce("+", D) / length(D)
  zmat <- s_sample %>%
    select(c("BMI", "handedness", "nihtbx_totalcomp_fc", "cbcl_scr_syn_totprob_t")) %>%
    as.matrix()

  list(
    s_sample = s_sample,
    site = site,
    covbat_mod = mod,
    ct_covbat = ct_covbat,
    sa_covbat = sa_covbat,
    fc_covbat = fc_covbat,
    ct_dist_sub = ct_dist,
    sa_dist_sub = sa_dist,
    fc_dist_sub = fc_dist,
    D = D,
    D_mean = D_mean,
    zmat = zmat
  )
}

compute_cor_mat <- function(sample_data, n_subsample = 854) {
  set.seed(1234)
  id_sub <- sample_data$s_sample %>%
    group_by(dx) %>%
    sample_frac(n_subsample / nrow(sample_data$s_sample), replace = FALSE) %>%
    pull(src_subject_id)

  cor_ct_sa <- distcor(sample_data$ct_dist_sub[id_sub, id_sub],
                       sample_data$sa_dist_sub[id_sub, id_sub])
  cor_ct_fc <- distcor(sample_data$ct_dist_sub[id_sub, id_sub],
                       sample_data$fc_dist_sub[id_sub, id_sub])
  cor_sa_fc <- distcor(sample_data$sa_dist_sub[id_sub, id_sub],
                       sample_data$fc_dist_sub[id_sub, id_sub])

  cor_mat <- matrix(
    c(1, cor_ct_sa, cor_ct_fc,
      cor_ct_sa, 1, cor_sa_fc,
      cor_ct_fc, cor_sa_fc, 1),
    nrow = 3,
    byrow = TRUE
  )
  rownames(cor_mat) <- colnames(cor_mat) <- c("CT", "SA", "FC")
  cor_mat
}

UGEE_analysis <- function(sample_data, group_number = c(2, 4), cor_mat) {
  if (group_number == 2) {
    group <- sample_data$s_sample$dx_bin_f
  } else if (group_number == 4) {
    group <- sample_data$s_sample$dx_f
  } else {
    stop("Number of groups is wrong.")
  }

  ugee1_nointer_time <- system.time({
    ugee1_nointer <- ugee1_general(
      dmat = sample_data$D_mean,
      grp_all = as.numeric(group),
      z = sample_data$zmat
    )
  })["elapsed"]
  cat("ugee1_nointer_time", ugee1_nointer_time, "\n")

  ugee1_interact_time <- system.time({
    ugee1_interact <- ugee1_general(
      sample_data$D_mean,
      grp_all = as.numeric(group),
      z = sample_data$zmat,
      include_interaction = TRUE
    )
  })["elapsed"]
  cat("ugee1_interact_time", ugee1_interact_time, "\n")

  ugee3_indep_nointer_time <- system.time({
    ugee3_indep_nointer <- ugee3_general(
      dij_all = sample_data$D,
      grp_all = as.numeric(group),
      z = sample_data$zmat
    )
  })["elapsed"]
  cat("ugee3_indep_nointer_time", ugee3_indep_nointer_time, "\n")

  ugee3_indep_covlast_time <- system.time({
    ugee3_indep_covlast <- ugee3_general(
      dij_all = sample_data$D,
      grp_all = as.numeric(group),
      z = sample_data$zmat,
      interaction_type = "cov_last"
    )
  })["elapsed"]
  cat("ugee3_indep_covlast_time", ugee3_indep_covlast_time, "\n")

  ugee3_corr_nointer_time <- system.time({
    ugee3_corr_nointer <- ugee3_general(
      dij_all = sample_data$D,
      grp_all = as.numeric(group),
      R_input = cor_mat,
      z = sample_data$zmat
    )
  })["elapsed"]
  cat("ugee3_corr_nointer_time", ugee3_corr_nointer_time, "\n")

  ugee3_corr_covlast_time <- system.time({
    ugee3_corr_covlast <- ugee3_general(
      dij_all = sample_data$D,
      grp_all = as.numeric(group),
      R_input = cor_mat,
      z = sample_data$zmat,
      interaction_type = "cov_last"
    )
  })["elapsed"]
  cat("ugee3_corr_covlast_time", ugee3_corr_covlast_time, "\n")

  list(
    UGEE1 = list(
      ugee1_nointer = ugee1_nointer,
      ugee1_interact = ugee1_interact,
      ugee1_nointer_time = ugee1_nointer_time,
      ugee1_interact_time = ugee1_interact_time
    ),
    UGEE3 = list(
      ugee3_indep_nointer = ugee3_indep_nointer,
      ugee3_indep_covlast = ugee3_indep_covlast,
      ugee3_corr_nointer = ugee3_corr_nointer,
      ugee3_corr_covlast = ugee3_corr_covlast,
      ugee3_indep_nointer_time = ugee3_indep_nointer_time,
      ugee3_indep_covlast_time = ugee3_indep_covlast_time,
      ugee3_corr_nointer_time = ugee3_corr_nointer_time,
      ugee3_corr_covlast_time = ugee3_corr_covlast_time
    ),
    group_number = group_number
  )
}

run_modality_model <- function(sample_data, cor_mat) {
  ugee3_indep_modality_time <- system.time({
    ugee3_indep_modality <- ugee3_general(
      dij_all = sample_data$D,
      grp_all = as.numeric(sample_data$s_sample$dx_bin_f),
      z = sample_data$zmat,
      interaction_type = "modality"
    )
  })["elapsed"]
  cat("ugee3_indep_modality_time", ugee3_indep_modality_time, "\n")

  ugee3_corr_modality_time <- system.time({
    ugee3_corr_modality <- ugee3_general(
      dij_all = sample_data$D,
      grp_all = as.numeric(sample_data$s_sample$dx_bin_f),
      R_input = cor_mat,
      z = sample_data$zmat,
      interaction_type = "modality"
    )
  })["elapsed"]
  cat("ugee3_corr_modality_time", ugee3_corr_modality_time, "\n")

  list(
    ugee3_indep_modality = ugee3_indep_modality,
    ugee3_corr_modality = ugee3_corr_modality,
    ugee3_indep_modality_time = ugee3_indep_modality_time,
    ugee3_corr_modality_time = ugee3_corr_modality_time
  )
}

summarize_ugee <- function(model, ugee_type = c("ugee1", "ugee3"), group_number, nsub,
                           has_interaction = FALSE) {
  ugee_type <- match.arg(ugee_type)

  within_idx <- if (group_number == 2) 1 else 1:3
  between_idx <- if (group_number == 2) 2 else 4:9
  res <- list()

  if (ugee_type == "ugee3") {
    res[[length(res) + 1]] <- cbind(
      model$theta[2:3],
      model$sigma_theta[2:3],
      model$theta[2:3] / model$sigma_theta[2:3] / sqrt(nsub),
      get_p(model, 2:3)$individual
    )
  } else {
    res[[length(res) + 1]] <- rbind(rep(NA, 4), rep(NA, 4))
  }

  scale_start <- if (ugee_type == "ugee1") 2 else 4
  scale_end <- scale_start + length(within_idx) - 1
  loc_start <- scale_end + 1
  loc_end <- loc_start + length(between_idx) - 1

  scale_terms <- scale_start:scale_end
  loc_terms <- loc_start:loc_end

  if (group_number == 2) {
    for (t in list(scale_terms, loc_terms)) {
      res[[length(res) + 1]] <- cbind(
        model$theta[t],
        model$sigma_theta[t],
        model$theta[t] / model$sigma_theta[t] / sqrt(nsub),
        get_p(model, t)$individual
      )
    }
  } else {
    res[[length(res) + 1]] <- c(NA, NA, NA, get_p(model, scale_terms)$overall)
    res[[length(res) + 1]] <- c(NA, NA, NA, get_p(model, loc_terms)$overall)
  }

  cov_start <- loc_end + 1
  cov_end <- cov_start + 3
  res[[length(res) + 1]] <- cbind(
    model$theta[cov_start:cov_end],
    model$sigma_theta[cov_start:cov_end],
    model$theta[cov_start:cov_end] / model$sigma_theta[cov_start:cov_end] / sqrt(nsub),
    get_p(model, cov_start:cov_end)$individual
  )

  if (has_interaction) {
    inter_scale <- (cov_end + 1):(cov_end + length(within_idx))
    inter_loc <- max(inter_scale) + (1:length(between_idx))

    if (group_number == 2) {
      for (t in list(inter_scale, inter_loc)) {
        res[[length(res) + 1]] <- cbind(
          model$theta[t],
          model$sigma_theta[t],
          model$theta[t] / model$sigma_theta[t] / sqrt(nsub),
          get_p(model, t)$individual
        )
      }
    } else {
      res[[length(res) + 1]] <- c(NA, NA, NA, get_p(model, inter_scale)$overall)
      res[[length(res) + 1]] <- c(NA, NA, NA, get_p(model, inter_loc)$overall)
    }
  }

  last_term <- if (has_interaction) max(inter_loc) else cov_end

  if (ugee_type == "ugee3") {
    res[[length(res) + 1]] <- c(NA, NA, NA, get_p(model, 2:last_term)$overall)
    res[[length(res) + 1]] <- c(NA, NA, NA, get_p(model, scale_start:last_term)$overall)
  } else {
    res[[length(res) + 1]] <- c(NA, NA, NA, get_p(model, scale_start:last_term)$overall)
    res[[length(res) + 1]] <- c(NA, NA, NA, get_p(model, scale_start:last_term)$overall)
  }

  do.call(rbind, res) %>%
    `colnames<-`(c("Coefficient", "SE", "Effect Size", "p-value"))
}

combine_results <- function(sample_data, ugee_results, group_number) {
  nsub <- nrow(sample_data$s_sample)

  ugee1_nointer <- summarize_ugee(ugee_results$UGEE1$ugee1_nointer,
                                  ugee_type = "ugee1",
                                  group_number = group_number,
                                  nsub = nsub)
  ugee1_interact <- summarize_ugee(ugee_results$UGEE1$ugee1_interact,
                                   ugee_type = "ugee1",
                                   group_number = group_number,
                                   nsub = nsub,
                                   has_interaction = TRUE)
  ugee3_indep_nointer <- summarize_ugee(ugee_results$UGEE3$ugee3_indep_nointer,
                                        ugee_type = "ugee3",
                                        group_number = group_number,
                                        nsub = nsub)
  ugee3_indep_covlast <- summarize_ugee(ugee_results$UGEE3$ugee3_indep_covlast,
                                        ugee_type = "ugee3",
                                        group_number = group_number,
                                        nsub = nsub,
                                        has_interaction = TRUE)
  ugee3_corr_nointer <- summarize_ugee(ugee_results$UGEE3$ugee3_corr_nointer,
                                       ugee_type = "ugee3",
                                       group_number = group_number,
                                       nsub = nsub)
  ugee3_corr_covlast <- summarize_ugee(ugee_results$UGEE3$ugee3_corr_covlast,
                                       ugee_type = "ugee3",
                                       group_number = group_number,
                                       nsub = nsub,
                                       has_interaction = TRUE)

  main_rows <- c("ModalitySA_CT", "ModalityFC_CT", "Scale", "Location",
                 "BMI", "Handedness", "Cognitive ability", "Psychopathology",
                 "Omnibus", "omnibus_nomodality")
  inter_rows <- c("ModalitySA_CT", "ModalityFC_CT", "Scale", "Location",
                  "BMI", "Handedness", "Cognitive ability", "Psychopathology",
                  "Scale x Psychopathology", "Location x Psychopathology",
                  "Omnibus", "omnibus_nomodality")

  metric_names <- c("Coefficient", "SE", "Effect_Size", "p_value")
  result_names <- c(
    paste("UGEEUni", metric_names, sep = "_"),
    paste("UGEE3Indep", metric_names, sep = "_"),
    paste("UGEE3Corr", metric_names, sep = "_")
  )

  big_df_nointer <- cbind(ugee1_nointer, ugee3_indep_nointer, ugee3_corr_nointer) %>%
    as.data.frame(check.names = FALSE) %>%
    `colnames<-`(result_names)
  big_df_nointer <- data.frame(Variable = main_rows, big_df_nointer,
                               check.names = FALSE)

  big_df_inter <- cbind(ugee1_interact, ugee3_indep_covlast, ugee3_corr_covlast) %>%
    as.data.frame(check.names = FALSE) %>%
    `colnames<-`(result_names)
  big_df_inter <- data.frame(Variable = inter_rows, big_df_inter,
                             check.names = FALSE)

  time <- cbind(
    ugee_results$UGEE1$ugee1_nointer_time,
    ugee_results$UGEE3$ugee3_indep_nointer_time,
    ugee_results$UGEE3$ugee3_corr_nointer_time
  ) %>%
    rbind(cbind(
      ugee_results$UGEE1$ugee1_interact_time,
      ugee_results$UGEE3$ugee3_indep_covlast_time,
      ugee_results$UGEE3$ugee3_corr_covlast_time
    )) %>%
    as.data.frame() %>%
    `colnames<-`(c("UGEE-Uni", "UGEE-Multi (indep)", "UGEE-Multi (corr)")) %>%
    mutate(Model = c("Main-effect model", "Interaction model (Group x CBCL)"),
           .before = 1)

  list(big_df_nointer = big_df_nointer,
       big_df_inter = big_df_inter,
       time = time)
}

summarize_modality_results <- function(sample_data, modality_results) {
  nsub <- nrow(sample_data$s_sample)
  terms <- 1:13

  indep <- cbind(
    modality_results$ugee3_indep_modality$theta[terms],
    modality_results$ugee3_indep_modality$sigma_theta[terms],
    modality_results$ugee3_indep_modality$theta[terms] /
      modality_results$ugee3_indep_modality$sigma_theta[terms] /
      sqrt(nsub),
    get_p(modality_results$ugee3_indep_modality, terms = terms)$individual
  )
  corr <- cbind(
    modality_results$ugee3_corr_modality$theta[terms],
    modality_results$ugee3_corr_modality$sigma_theta[terms],
    modality_results$ugee3_corr_modality$theta[terms] /
      modality_results$ugee3_corr_modality$sigma_theta[terms] /
      sqrt(nsub),
    get_p(modality_results$ugee3_corr_modality, terms = terms)$individual
  )

  rows <- c("ModalitySA_CT", "ModalityFC_CT", "Scale", "Location",
            "BMI", "Handedness", "Cognitive ability", "Psychopathology",
            "ModalitySA_CT x Scale", "ModalitySA_CT x Location",
            "ModalityFC_CT x Scale", "ModalityFC_CT x Location",
            "Omnibus")

  metric_names <- c("Coefficient", "SE", "Effect_Size", "p_value")
  result_names <- c(
    paste("UGEE3Indep", metric_names, sep = "_"),
    paste("UGEE3Corr", metric_names, sep = "_")
  )

  out <- cbind(indep, corr) %>%
    as.data.frame(check.names = FALSE) %>%
    `colnames<-`(result_names)
  data.frame(Variable = rows, out, check.names = FALSE)
}

sample_data_file <- file.path(output_dir, "sample_data100_covbat.rds")
cor_mat_file <- file.path(output_dir, "cor_mat_covbat.rds")
two_group_file <- file.path(output_dir, "UGEE_sample100_2groups_covbat.rds")
four_group_file <- file.path(output_dir, "UGEE_sample100_4groups_covbat.rds")
modality_file <- file.path(output_dir, "UGEE3_modality_group_covbat.rds")

if (file.exists(sample_data_file) && !force_covbat) {
  message("Reading cached CovBat sample data: ", sample_data_file)
  sample_data100_covbat <- readRDS(sample_data_file)
} else {
  sample_data100_covbat <- build_covbat_sample_data()
  saveRDS(sample_data100_covbat, sample_data_file)
}

if (file.exists(cor_mat_file) && !force_covbat) {
  message("Reading cached CovBat correlation matrix: ", cor_mat_file)
  cor_mat_covbat <- readRDS(cor_mat_file)
} else {
  cor_mat_covbat <- compute_cor_mat(sample_data100_covbat)
  saveRDS(cor_mat_covbat, cor_mat_file)
}

message("CovBat working correlation matrix:")
print(cor_mat_covbat)

if (file.exists(two_group_file) && !force_ugee) {
  message("Reading cached two-group UGEE results: ", two_group_file)
  UGEE_sample100_2groups_covbat <- readRDS(two_group_file)
} else {
  UGEE_sample100_2groups_covbat <- UGEE_analysis(
    sample_data = sample_data100_covbat,
    group_number = 2,
    cor_mat = cor_mat_covbat
  )
  saveRDS(UGEE_sample100_2groups_covbat, two_group_file)
}

if (file.exists(four_group_file) && !force_ugee) {
  message("Reading cached four-group UGEE results: ", four_group_file)
  UGEE_sample100_4groups_covbat <- readRDS(four_group_file)
} else {
  UGEE_sample100_4groups_covbat <- UGEE_analysis(
    sample_data = sample_data100_covbat,
    group_number = 4,
    cor_mat = cor_mat_covbat
  )
  saveRDS(UGEE_sample100_4groups_covbat, four_group_file)
}

if (file.exists(modality_file) && !force_ugee) {
  message("Reading cached group-by-modality UGEE results: ", modality_file)
  UGEE3_modality_group_covbat <- readRDS(modality_file)
} else {
  UGEE3_modality_group_covbat <- run_modality_model(
    sample_data = sample_data100_covbat,
    cor_mat = cor_mat_covbat
  )
  saveRDS(UGEE3_modality_group_covbat, modality_file)
}

results2_covbat <- combine_results(sample_data100_covbat,
                                   UGEE_sample100_2groups_covbat,
                                   group_number = 2)
results3_covbat <- combine_results(sample_data100_covbat,
                                   UGEE_sample100_4groups_covbat,
                                   group_number = 4)
results_modality_covbat <- summarize_modality_results(sample_data100_covbat,
                                                      UGEE3_modality_group_covbat)

write.csv(results2_covbat$big_df_nointer,
          file.path(output_dir, "table_two_group_main_covbat.csv"),
          row.names = FALSE)
write.csv(results2_covbat$big_df_inter,
          file.path(output_dir, "table_two_group_group_cbcl_covbat.csv"),
          row.names = FALSE)
write.csv(results2_covbat$time,
          file.path(output_dir, "table_two_group_time_covbat.csv"),
          row.names = FALSE)

write.csv(results_modality_covbat,
          file.path(output_dir, "table_two_group_group_modality_covbat.csv"),
          row.names = FALSE)

write.csv(results3_covbat$big_df_nointer,
          file.path(output_dir, "table_four_group_main_covbat.csv"),
          row.names = FALSE)
write.csv(results3_covbat$big_df_inter,
          file.path(output_dir, "table_four_group_group_cbcl_covbat.csv"),
          row.names = FALSE)
write.csv(results3_covbat$time,
          file.path(output_dir, "table_four_group_time_covbat.csv"),
          row.names = FALSE)

message("Done. Outputs are in: ", output_dir)
