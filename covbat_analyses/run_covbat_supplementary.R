#!/usr/bin/env Rscript
# Regenerates the descriptive/exploratory pieces of the ABCD analysis
# (PCoA plots, distance-correlation heatmap, PCA scree plot, the 10%-subsample
# SiMMR-vs-UGEE comparison table, and the group-by-modality visualization)
# using the CovBat-harmonized distances, so that these become the primary
# versions per the R2C8 revision (site-harmonized analysis promoted to primary).

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(ape)
  library(dcortools)
  library(SiMMR)
  library(tibble)
})

project_dir <- normalizePath(getwd())
abcd_dir <- file.path(project_dir, "ABCD")
output_dir <- file.path(project_dir, "covbat_analyses", "outputs")

get_p <- function(model, terms, ndigit = 3) {
  waldstat <- t(model$theta[terms]) %*%
    solve(model$Sigma_theta[terms, terms]) %*%
    model$theta[terms]
  overall <- round(1 - pchisq(waldstat, df = length(terms)), ndigit)
  individual <- sapply(terms, function(i) {
    round(
      1 - pchisq(
        t(model$theta[i]) %*% solve(model$Sigma_theta[i, i]) %*% model$theta[i],
        df = 1
      ),
      ndigit
    )
  })
  list(overall = overall, individual = individual)
}

message("Loading covbat full-sample harmonized data...")
sample_data100_covbat <- readRDS(file.path(output_dir, "sample_data100_covbat.rds"))
cor_mat_covbat <- readRDS(file.path(output_dir, "cor_mat_covbat.rds"))

# ---- Build the 10% subsample from the covbat-harmonized full-sample distances,
# reusing the exact same subject IDs as the original (non-harmonized) 10% subsample
# so results are directly comparable. ----
sample_data10_orig <- readRDS(file.path(abcd_dir, "sample_data10.rds"))
id10 <- sample_data10_orig$s_sample$src_subject_id

s_sample10 <- sample_data100_covbat$s_sample %>% filter(src_subject_id %in% id10)
s_sample10 <- s_sample10[match(id10, s_sample10$src_subject_id), ]
stopifnot(identical(s_sample10$src_subject_id, id10))

ct_dist_sub10 <- sample_data100_covbat$ct_dist_sub[id10, id10]
sa_dist_sub10 <- sample_data100_covbat$sa_dist_sub[id10, id10]
fc_dist_sub10 <- sample_data100_covbat$fc_dist_sub[id10, id10]

D10 <- list(as.matrix(ct_dist_sub10), as.matrix(sa_dist_sub10), as.matrix(fc_dist_sub10))
D_mean10 <- Reduce("+", D10) / length(D10)
zmat10 <- s_sample10 %>%
  select(BMI, handedness, nihtbx_totalcomp_fc, cbcl_scr_syn_totprob_t) %>%
  as.matrix()

sample_data10_covbat <- list(
  s_sample = s_sample10,
  ct_dist_sub = ct_dist_sub10,
  sa_dist_sub = sa_dist_sub10,
  fc_dist_sub = fc_dist_sub10,
  D = D10,
  D_mean = D_mean10,
  zmat = zmat10
)
saveRDS(sample_data10_covbat, file.path(output_dir, "sample_data10_covbat.rds"))

# ---- PCoA plots (2-group and 4-group) ----
message("Building PCoA plots...")
get_pcoa <- function(distmat, dx, dx_binary) {
  pcoa <- cmdscale(distmat, k = 2, eig = TRUE, add = TRUE)
  pcoa_data <- as.data.frame(pcoa$points)
  pcoa_data$item <- rownames(pcoa_data)
  pe <- format(round(100 * pcoa$eig / sum(pcoa$eig), 1), nsmall = 1)
  pcoa_data_4 <- cbind(pcoa_data, dx = dx)
  pcoa_data_2 <- cbind(pcoa_data, dx_binary = dx_binary)

  p1 <- ggplot(pcoa_data_4, aes(x = V1, y = V2, color = dx)) +
    geom_point(alpha = 0.6) +
    labs(x = paste0("PCo1 (", pe[1], "%)"), y = paste0("PCo2 (", pe[2], "%)")) +
    theme_bw()
  p2 <- ggplot(pcoa_data_2, aes(x = V1, y = V2, color = dx_binary)) +
    geom_point(alpha = 0.6) +
    labs(x = paste0("PCo1 (", pe[1], "%)"), y = paste0("PCo2 (", pe[2], "%)")) +
    theme_bw()
  list(p1 = p1, p2 = p2)
}

dx4 <- s_sample10$dx_f
dx2 <- s_sample10$dx_bin_f

pcoa_ct <- get_pcoa(ct_dist_sub10, dx4, dx2)
pcoa_sa <- get_pcoa(sa_dist_sub10, dx4, dx2)
pcoa_fc <- get_pcoa(fc_dist_sub10, dx4, dx2)

pcoa_all_2group <- ggarrange(
  pcoa_ct$p2 + ggtitle("CT modality"),
  pcoa_sa$p2 + ggtitle("SA modality"),
  pcoa_fc$p2 + ggtitle("FC modality"),
  ncol = 3, common.legend = TRUE, legend = "bottom"
)
pcoa_all_2group <- annotate_figure(
  pcoa_all_2group,
  top = text_grob("PCoA by Modality (CovBat-harmonized)", face = "bold", size = 14)
)
ggsave(file.path(abcd_dir, "pcoa_all_covbat.jpg"), plot = pcoa_all_2group,
       width = 10, height = 4, dpi = 600)

pcoa_all_4group <- ggarrange(
  pcoa_ct$p1 + ggtitle("CT modality"),
  pcoa_sa$p1 + ggtitle("SA modality"),
  pcoa_fc$p1 + ggtitle("FC modality"),
  ncol = 3, common.legend = TRUE, legend = "bottom"
)
pcoa_all_4group <- annotate_figure(
  pcoa_all_4group,
  top = text_grob("PCoA by Modality (Four Groups, CovBat-harmonized)", face = "bold", size = 14)
)
ggsave(file.path(abcd_dir, "pcoa_all_4groups_covbat.jpg"), plot = pcoa_all_4group,
       width = 10, height = 4, dpi = 600)

# ---- Distance correlation heatmap (reuse the already-computed covbat correlation
# matrix, which was estimated on a matched ~10% stratified subsample). ----
message("Building distance-correlation heatmap...")
df_cor <- as.data.frame(as.table(cor_mat_covbat))
colnames(df_cor) <- c("Var1", "Var2", "Correlation")

ggplot(df_cor, aes(Var1, Var2, fill = Correlation)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white",
                       midpoint = 0, limit = c(-1, 1), space = "Lab") +
  geom_text(aes(label = sprintf("%.2f", Correlation)), color = "black", size = 5) +
  theme_minimal() +
  labs(fill = "Distance Correlation", x = "", y = "") +
  theme(
    axis.text.x  = element_text(size = 14, hjust = 1),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 12)
  )
ggsave(file.path(abcd_dir, "correlation_covbat.jpg"), width = 7, height = 5, dpi = 600)

# ---- PCA scree plot on the 10% subsample average distance ----
message("Building PCA scree plot...")
pc <- prcomp(D_mean10, center = TRUE, scale. = TRUE)
var_explained <- pc$sdev^2
prop <- var_explained / sum(var_explained)
cumprop <- cumsum(prop)
n_pc <- which(cumprop >= 0.9)[1]
message("n_pc (>=90% cumulative variance): ", n_pc)

df_pca <- tibble(PC = seq_along(prop), Explained = prop, Cumulative = cumprop) %>%
  slice(1:10)

ggplot(df_pca, aes(x = PC)) +
  geom_col(aes(y = Explained), fill = "skyblue") +
  geom_line(aes(y = Cumulative), color = "red", linewidth = 1) +
  geom_point(aes(y = Cumulative), color = "red") +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "gray40") +
  geom_hline(yintercept = 0.9, linetype = "dashed", color = "gray40") +
  annotate("text", x = 10, y = 0.8, label = "80%", vjust = -0.5, hjust = 1, size = 4) +
  annotate("text", x = 10, y = 0.9, label = "90%", vjust = -0.5, hjust = 1, size = 4) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(x = "Principal Component", y = "Explained / Cumulative Variance",
       title = "Scree Plot with Cumulative Variance (CovBat-harmonized)") +
  theme_bw()
ggsave(file.path(abcd_dir, "pca_covbat.jpg"), width = 6, height = 4, dpi = 600)

saveRDS(n_pc, file.path(output_dir, "n_pc_covbat.rds"))

# ---- SiMMR vs. UGEE on the 10% covbat-harmonized subsample (Table 1 equivalent) ----
message("Running SiMMR (no interaction) on covbat 10% subsample...")
simmr_nointer_time <- system.time({
  simmr_nointer <- simmr(
    D = D10,
    X = list(group = s_sample10$dx_bin_f,
             BMI = s_sample10$BMI,
             handedness = s_sample10$handedness,
             nihtbx_totalcomp_fc = s_sample10$nihtbx_totalcomp_fc,
             cbcl_scr_syn_totprob_t = s_sample10$cbcl_scr_syn_totprob_t),
    variables = c("group", "BMI", "handedness",
                 "nihtbx_totalcomp_fc", "cbcl_scr_syn_totprob_t"),
    pc.n = n_pc,
    n.perm = 100
  )
})["elapsed"]
message("simmr_nointer_time: ", simmr_nointer_time)

message("Running SiMMR (interaction) on covbat 10% subsample...")
simmr_interact_time <- system.time({
  simmr_interact <- simmr(
    D = D10,
    X = list(group = s_sample10$dx_bin_f,
             BMI = s_sample10$BMI,
             handedness = s_sample10$handedness,
             nihtbx_totalcomp_fc = s_sample10$nihtbx_totalcomp_fc,
             cbcl_scr_syn_totprob_t = s_sample10$cbcl_scr_syn_totprob_t,
             interaction = s_sample10$cbcl_scr_syn_totprob_t *
               (as.numeric(s_sample10$dx_bin_f) - 1)),
    variables = c("group", "BMI", "handedness", "nihtbx_totalcomp_fc",
                 "cbcl_scr_syn_totprob_t", "interaction"),
    pc.n = n_pc,
    n.perm = 100
  )
})["elapsed"]
message("simmr_interact_time: ", simmr_interact_time)

saveRDS(
  list(simmr_nointer = simmr_nointer, simmr_interact = simmr_interact,
       simmr_nointer_time = simmr_nointer_time, simmr_interact_time = simmr_interact_time),
  file.path(output_dir, "SiMMR_2groups_covbat.rds")
)

# ---- UGEE on the covbat 10% subsample (for the Table 1 comparison columns) ----
message("Running UGEE on covbat 10% subsample...")
source_functions_env <- new.env()
sourceCpp <- Rcpp::sourceCpp
sourceCpp(file.path(abcd_dir, "ugee1_general_V3.cpp"), showOutput = FALSE)
sourceCpp(file.path(abcd_dir, "ugee3_general_V3.cpp"), showOutput = FALSE)

cor_mat_10 <- cor_mat_covbat  # matched ~10% stratified subsample already

ugee1_nointer_time <- system.time({
  ugee1_nointer <- ugee1_general(dmat = D_mean10, grp_all = as.numeric(dx2), z = zmat10)
})["elapsed"]
ugee1_interact_time <- system.time({
  ugee1_interact <- ugee1_general(D_mean10, grp_all = as.numeric(dx2), z = zmat10,
                                  include_interaction = TRUE)
})["elapsed"]
ugee3_indep_nointer_time <- system.time({
  ugee3_indep_nointer <- ugee3_general(dij_all = D10, grp_all = as.numeric(dx2), z = zmat10)
})["elapsed"]
ugee3_indep_covlast_time <- system.time({
  ugee3_indep_covlast <- ugee3_general(dij_all = D10, grp_all = as.numeric(dx2), z = zmat10,
                                       interaction_type = "cov_last")
})["elapsed"]
ugee3_corr_nointer_time <- system.time({
  ugee3_corr_nointer <- ugee3_general(dij_all = D10, grp_all = as.numeric(dx2),
                                      R_input = cor_mat_10, z = zmat10)
})["elapsed"]
ugee3_corr_covlast_time <- system.time({
  ugee3_corr_covlast <- ugee3_general(dij_all = D10, grp_all = as.numeric(dx2),
                                      R_input = cor_mat_10, z = zmat10,
                                      interaction_type = "cov_last")
})["elapsed"]

UGEE_sample10_2groups_covbat <- list(
  UGEE1 = list(ugee1_nointer = ugee1_nointer, ugee1_interact = ugee1_interact,
              ugee1_nointer_time = ugee1_nointer_time, ugee1_interact_time = ugee1_interact_time),
  UGEE3 = list(ugee3_indep_nointer = ugee3_indep_nointer, ugee3_indep_covlast = ugee3_indep_covlast,
              ugee3_corr_nointer = ugee3_corr_nointer, ugee3_corr_covlast = ugee3_corr_covlast,
              ugee3_indep_nointer_time = ugee3_indep_nointer_time,
              ugee3_indep_covlast_time = ugee3_indep_covlast_time,
              ugee3_corr_nointer_time = ugee3_corr_nointer_time,
              ugee3_corr_covlast_time = ugee3_corr_covlast_time),
  group_number = 2
)
saveRDS(UGEE_sample10_2groups_covbat, file.path(output_dir, "UGEE_sample10_2groups_covbat.rds"))

get_p_omni <- function(model, terms) get_p(model, terms)$overall

table1_covbat <- data.frame(
  Model = c("Main-effect model", "Main-effect model", "Main-effect model",
           "Interaction model (Group x CBCL)", "Interaction model (Group x CBCL)",
           "Interaction model (Group x CBCL)"),
  Metric = rep(c("p_omnibus", "p_omnibus_nomodality", "time_sec"), 2),
  SiMMR_D = c(NA, simmr_nointer$perm.p[["group"]], simmr_nointer_time,
             NA, simmr_interact$perm.p[["group"]], simmr_interact_time),
  UGEE_Uni = c(NA, get_p_omni(ugee1_nointer, 2:5), ugee1_nointer_time,
              NA, get_p_omni(ugee1_interact, 2:7), ugee1_interact_time),
  UGEE_Multi_indep = c(get_p_omni(ugee3_indep_nointer, 2:5), get_p_omni(ugee3_indep_nointer, 4:5),
                      ugee3_indep_nointer_time,
                      get_p_omni(ugee3_indep_covlast, 2:9), get_p_omni(ugee3_indep_covlast, 4:9),
                      ugee3_indep_covlast_time),
  UGEE_Multi_corr = c(get_p_omni(ugee3_corr_nointer, 2:5), get_p_omni(ugee3_corr_nointer, 4:5),
                     ugee3_corr_nointer_time,
                     get_p_omni(ugee3_corr_covlast, 2:9), get_p_omni(ugee3_corr_covlast, 4:9),
                     ugee3_corr_covlast_time)
)
write.csv(table1_covbat, file.path(output_dir, "table1_simmr_comparison_covbat.csv"), row.names = FALSE)
print(table1_covbat)

message("Done. Supplementary covbat outputs written to: ", output_dir,
       " and figures to: ", abcd_dir)
