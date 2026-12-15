#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(dplyr))

project_dir <- normalizePath(getwd())
output_dir <- file.path(project_dir, "covbat_analyses", "outputs")

get_p <- function(model, terms, ndigit = 3) {
  waldstat <- t(model$theta[terms]) %*%
    solve(model$Sigma_theta[terms, terms]) %*%
    model$theta[terms]
  round(1 - pchisq(waldstat, df = length(terms)), ndigit)
}

simmr_res <- readRDS(file.path(output_dir, "SiMMR_2groups_covbat.rds"))
ugee10 <- readRDS(file.path(output_dir, "UGEE_sample10_2groups_covbat.rds"))

simmr_nointer <- simmr_res$simmr_nointer
simmr_interact <- simmr_res$simmr_interact

ugee1_nointer <- ugee10$UGEE1$ugee1_nointer
ugee1_interact <- ugee10$UGEE1$ugee1_interact
ugee3_indep_nointer <- ugee10$UGEE3$ugee3_indep_nointer
ugee3_indep_covlast <- ugee10$UGEE3$ugee3_indep_covlast
ugee3_corr_nointer <- ugee10$UGEE3$ugee3_corr_nointer
ugee3_corr_covlast <- ugee10$UGEE3$ugee3_corr_covlast

table1_covbat <- data.frame(
  Model = c("Main-effect model", "Main-effect model", "Main-effect model",
           "Interaction model (Group x CBCL)", "Interaction model (Group x CBCL)",
           "Interaction model (Group x CBCL)"),
  Metric = rep(c("p_omnibus_SiMMR_D_or_omnibus", "p_omnibus_nomodality", "time_sec"), 2),
  SiMMR_D = c(NA, simmr_nointer$perm.p[["Dempster"]], simmr_res$simmr_nointer_time,
             NA, simmr_interact$perm.p[["Dempster"]], simmr_res$simmr_interact_time),
  SiMMR_PC = c(NA, simmr_nointer$perm.p[["PC.Wilks"]], simmr_res$simmr_nointer_time,
              NA, simmr_interact$perm.p[["PC.Wilks"]], simmr_res$simmr_interact_time),
  UGEE_Uni = c(NA, get_p(ugee1_nointer, 2:5), ugee10$UGEE1$ugee1_nointer_time,
              NA, get_p(ugee1_interact, 2:7), ugee10$UGEE1$ugee1_interact_time),
  UGEE_Multi_indep = c(get_p(ugee3_indep_nointer, 2:5), get_p(ugee3_indep_nointer, 4:5),
                      ugee10$UGEE3$ugee3_indep_nointer_time,
                      get_p(ugee3_indep_covlast, 2:9), get_p(ugee3_indep_covlast, 4:9),
                      ugee10$UGEE3$ugee3_indep_covlast_time),
  UGEE_Multi_corr = c(get_p(ugee3_corr_nointer, 2:5), get_p(ugee3_corr_nointer, 4:5),
                     ugee10$UGEE3$ugee3_corr_nointer_time,
                     get_p(ugee3_corr_covlast, 2:9), get_p(ugee3_corr_covlast, 4:9),
                     ugee10$UGEE3$ugee3_corr_covlast_time)
)
write.csv(table1_covbat, file.path(output_dir, "table1_simmr_comparison_covbat.csv"), row.names = FALSE)
print(table1_covbat, digits = 4)
