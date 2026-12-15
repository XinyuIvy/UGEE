#!/usr/bin/env Rscript
# Regenerates the two ABCD PCoA figures (2-group and 4-group) with a data
# ellipse per group, matching the style used in scale_location_pcoa.jpg.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
})

project_dir <- normalizePath(getwd())
output_dir <- file.path(project_dir, "covbat_analyses", "outputs")
abcd_dir <- file.path(project_dir, "ABCD")
manuscript_dir <- file.path(project_dir, "Multi-modality-manuscript")

sample_data10_covbat <- readRDS(file.path(output_dir, "sample_data10_covbat.rds"))
dx4 <- sample_data10_covbat$s_sample$dx_f
dx2 <- sample_data10_covbat$s_sample$dx_bin_f

get_pcoa <- function(distmat, dx, dx_binary) {
  pcoa <- cmdscale(distmat, k = 2, eig = TRUE, add = TRUE)
  pcoa_data <- as.data.frame(pcoa$points)
  pcoa_data$item <- rownames(pcoa_data)
  pe <- format(round(100 * pcoa$eig / sum(pcoa$eig), 1), nsmall = 1)
  pcoa_data_4 <- cbind(pcoa_data, dx = dx)
  pcoa_data_2 <- cbind(pcoa_data, dx_binary = dx_binary)

  p1 <- ggplot(pcoa_data_4, aes(x = V1, y = V2, color = dx)) +
    geom_point(alpha = 0.6) +
    stat_ellipse(level = 0.68, linewidth = 0.8) +
    labs(x = paste0("PCo1 (", pe[1], "%)"), y = paste0("PCo2 (", pe[2], "%)")) +
    theme_bw()
  p2 <- ggplot(pcoa_data_2, aes(x = V1, y = V2, color = dx_binary)) +
    geom_point(alpha = 0.6) +
    stat_ellipse(level = 0.68, linewidth = 0.8) +
    labs(x = paste0("PCo1 (", pe[1], "%)"), y = paste0("PCo2 (", pe[2], "%)")) +
    theme_bw()
  list(p1 = p1, p2 = p2)
}

pcoa_ct <- get_pcoa(sample_data10_covbat$ct_dist_sub, dx4, dx2)
pcoa_sa <- get_pcoa(sample_data10_covbat$sa_dist_sub, dx4, dx2)
pcoa_fc <- get_pcoa(sample_data10_covbat$fc_dist_sub, dx4, dx2)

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
ggsave(file.path(manuscript_dir, "pcoa_all.jpg"), plot = pcoa_all_2group,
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
ggsave(file.path(manuscript_dir, "pcoa_all_4groups.jpg"), plot = pcoa_all_4group,
      width = 10, height = 4, dpi = 600)

message("Done. Regenerated PCoA plots with ellipses.")
