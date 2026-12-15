#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(dplyr))

output_dir <- "./covbat_analyses/outputs"

fmt <- function(x, digits) {
  if (is.na(x)) return("--")
  formatC(x, format = "f", digits = digits)
}

row_line <- function(df, i, has_uni) {
  coef_d <- 4; es_d <- 3; p_d <- 3
  cols <- if (has_uni) {
    c("UGEEUni_Coefficient","UGEEUni_Effect_Size","UGEEUni_p_value",
      "UGEE3Indep_Coefficient","UGEE3Indep_Effect_Size","UGEE3Indep_p_value",
      "UGEE3Corr_Coefficient","UGEE3Corr_Effect_Size","UGEE3Corr_p_value")
  } else {
    c("UGEE3Indep_Coefficient","UGEE3Indep_Effect_Size","UGEE3Indep_p_value",
      "UGEE3Corr_Coefficient","UGEE3Corr_Effect_Size","UGEE3Corr_p_value")
  }
  vals <- sapply(cols, function(cn) {
    v <- df[[cn]][i]
    d <- if (grepl("Coefficient", cn)) coef_d else if (grepl("Effect_Size", cn)) es_d else p_d
    fmt(v, d)
  })
  paste(df$Variable[i], paste(vals, collapse = " & "), sep = " & ")
}

print_table <- function(fname, has_uni = TRUE) {
  df <- read.csv(file.path(output_dir, fname), check.names = FALSE)
  cat("\n==== ", fname, " ====\n")
  for (i in seq_len(nrow(df))) {
    cat(row_line(df, i, has_uni), "\\\\\n")
  }
}

print_table("table_two_group_main_covbat.csv")
print_table("table_two_group_group_cbcl_covbat.csv")
print_table("table_two_group_group_modality_covbat.csv", has_uni = FALSE)
print_table("table_four_group_main_covbat.csv")
print_table("table_four_group_group_cbcl_covbat.csv")
