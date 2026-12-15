#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
})

project_dir <- normalizePath(file.path(getwd()), mustWork = TRUE)
if (basename(project_dir) == "covbat_analyses") {
  project_dir <- normalizePath(file.path(project_dir, ".."), mustWork = TRUE)
}
output_dir <- file.path(project_dir, "covbat_analyses", "outputs")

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

summarize_ugee <- function(model, ugee_type = c("ugee1", "ugee3"), group_number, nsub,
                           has_interaction = FALSE) {
  ugee_type <- match.arg(ugee_type)
  within_idx <- if (group_number == 2) 1 else 1:3
  between_idx <- if (group_number == 2) 2 else 4:9
  res <- list()

  add_terms <- function(terms) {
    cbind(
      model$theta[terms],
      sqrt(model$sigma_theta[terms]),
      model$theta[terms] / sqrt(model$sigma_theta[terms]) / sqrt(nsub),
      get_p(model, terms)$individual
    )
  }

  if (ugee_type == "ugee3") {
    res[[length(res) + 1]] <- add_terms(2:3)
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
    for (terms in list(scale_terms, loc_terms)) {
      res[[length(res) + 1]] <- add_terms(terms)
    }
  } else {
    res[[length(res) + 1]] <- c(NA, NA, NA, get_p(model, scale_terms)$overall)
    res[[length(res) + 1]] <- c(NA, NA, NA, get_p(model, loc_terms)$overall)
  }

  cov_start <- loc_end + 1
  cov_end <- cov_start + 3
  res[[length(res) + 1]] <- add_terms(cov_start:cov_end)

  if (has_interaction) {
    inter_scale <- (cov_end + 1):(cov_end + length(within_idx))
    inter_loc <- max(inter_scale) + (1:length(between_idx))
    if (group_number == 2) {
      for (terms in list(inter_scale, inter_loc)) {
        res[[length(res) + 1]] <- add_terms(terms)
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

  out <- do.call(rbind, res)
  colnames(out) <- c("Coefficient", "Std_Error", "Effect_Size", "p_value")
  out
}

combine_results <- function(sample_data, ugee_results, group_number) {
  nsub <- nrow(sample_data$s_sample)
  ugee1_nointer <- summarize_ugee(ugee_results$UGEE1$ugee1_nointer, "ugee1", group_number, nsub)
  ugee1_interact <- summarize_ugee(ugee_results$UGEE1$ugee1_interact, "ugee1", group_number, nsub, TRUE)
  ugee3_indep_nointer <- summarize_ugee(ugee_results$UGEE3$ugee3_indep_nointer, "ugee3", group_number, nsub)
  ugee3_indep_covlast <- summarize_ugee(ugee_results$UGEE3$ugee3_indep_covlast, "ugee3", group_number, nsub, TRUE)
  ugee3_corr_nointer <- summarize_ugee(ugee_results$UGEE3$ugee3_corr_nointer, "ugee3", group_number, nsub)
  ugee3_corr_covlast <- summarize_ugee(ugee_results$UGEE3$ugee3_corr_covlast, "ugee3", group_number, nsub, TRUE)

  main_rows <- c("ModalitySA_CT", "ModalityFC_CT", "Scale", "Location",
                 "BMI", "Handedness", "Cognitive ability", "Psychopathology",
                 "Omnibus", "omnibus_nomodality")
  inter_rows <- c("ModalitySA_CT", "ModalityFC_CT", "Scale", "Location",
                  "BMI", "Handedness", "Cognitive ability", "Psychopathology",
                  "Scale x Psychopathology", "Location x Psychopathology",
                  "Omnibus", "omnibus_nomodality")
  metric_names <- c("Coefficient", "Std_Error", "Effect_Size", "p_value")
  result_names <- c(paste("UGEEUni", metric_names, sep = "_"),
                    paste("UGEE3Indep", metric_names, sep = "_"),
                    paste("UGEE3Corr", metric_names, sep = "_"))

  big_df_nointer <- as.data.frame(cbind(ugee1_nointer, ugee3_indep_nointer, ugee3_corr_nointer))
  colnames(big_df_nointer) <- result_names
  big_df_nointer <- data.frame(Variable = main_rows, big_df_nointer, check.names = FALSE)

  big_df_inter <- as.data.frame(cbind(ugee1_interact, ugee3_indep_covlast, ugee3_corr_covlast))
  colnames(big_df_inter) <- result_names
  big_df_inter <- data.frame(Variable = inter_rows, big_df_inter, check.names = FALSE)

  time <- data.frame(
    Model = c("Main-effect model", "Interaction model (Group x CBCL)"),
    `UGEE-Uni` = c(ugee_results$UGEE1$ugee1_nointer_time,
                   ugee_results$UGEE1$ugee1_interact_time),
    `UGEE-Multi (indep)` = c(ugee_results$UGEE3$ugee3_indep_nointer_time,
                             ugee_results$UGEE3$ugee3_indep_covlast_time),
    `UGEE-Multi (corr)` = c(ugee_results$UGEE3$ugee3_corr_nointer_time,
                            ugee_results$UGEE3$ugee3_corr_covlast_time),
    check.names = FALSE
  )

  list(big_df_nointer = big_df_nointer, big_df_inter = big_df_inter, time = time)
}

summarize_modality_results <- function(sample_data, modality_results) {
  nsub <- nrow(sample_data$s_sample)
  terms <- 2:13
  build <- function(model) {
    cbind(
      model$theta[terms],
      sqrt(model$sigma_theta[terms]),
      model$theta[terms] / sqrt(model$sigma_theta[terms]) / sqrt(nsub),
      get_p(model, terms = terms)$individual
    )
  }
  indep <- build(modality_results$ugee3_indep_modality)
  corr <- build(modality_results$ugee3_corr_modality)
  rows <- c("ModalitySA_CT", "ModalityFC_CT", "Scale", "Location",
            "BMI", "Handedness", "Cognitive ability", "Psychopathology",
            "ModalitySA_CT x Scale", "ModalitySA_CT x Location",
            "ModalityFC_CT x Scale", "ModalityFC_CT x Location")
  metric_names <- c("Coefficient", "Std_Error", "Effect_Size", "p_value")
  out <- as.data.frame(cbind(indep, corr))
  colnames(out) <- c(paste("UGEE3Indep", metric_names, sep = "_"),
                     paste("UGEE3Corr", metric_names, sep = "_"))
  data.frame(Variable = rows, out, check.names = FALSE)
}

# Avoid loading the large harmonized distance object when regenerating tables.
# All fitted UGEE objects below used the full ABCD analytic sample.
sample_data100_covbat <- list(s_sample = data.frame(id = seq_len(8543)))
UGEE_sample100_2groups_covbat <- readRDS(file.path(output_dir, "UGEE_sample100_2groups_covbat.rds"))
UGEE_sample100_4groups_covbat <- readRDS(file.path(output_dir, "UGEE_sample100_4groups_covbat.rds"))
UGEE3_modality_group_covbat <- readRDS(file.path(output_dir, "UGEE3_modality_group_covbat.rds"))

results2_covbat <- combine_results(sample_data100_covbat, UGEE_sample100_2groups_covbat, 2)
results3_covbat <- combine_results(sample_data100_covbat, UGEE_sample100_4groups_covbat, 4)
results_modality_covbat <- summarize_modality_results(sample_data100_covbat, UGEE3_modality_group_covbat)

write.csv(results2_covbat$big_df_nointer, file.path(output_dir, "table_two_group_main_covbat.csv"), row.names = FALSE)
write.csv(results2_covbat$big_df_inter, file.path(output_dir, "table_two_group_group_cbcl_covbat.csv"), row.names = FALSE)
write.csv(results2_covbat$time, file.path(output_dir, "table_two_group_time_covbat.csv"), row.names = FALSE)
write.csv(results_modality_covbat, file.path(output_dir, "table_two_group_group_modality_covbat.csv"), row.names = FALSE)
write.csv(results3_covbat$big_df_nointer, file.path(output_dir, "table_four_group_main_covbat.csv"), row.names = FALSE)
write.csv(results3_covbat$big_df_inter, file.path(output_dir, "table_four_group_group_cbcl_covbat.csv"), row.names = FALSE)
write.csv(results3_covbat$time, file.path(output_dir, "table_four_group_time_covbat.csv"), row.names = FALSE)

message("Corrected CovBat tables written to: ", output_dir)
