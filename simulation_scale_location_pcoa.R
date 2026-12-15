#!/usr/bin/env Rscript
# Illustrative simulation for R3C5: generate data under a pure scale-only
# effect and a pure location-only effect (reusing the same DGP as the
# "Scale"/"Location" scenarios in the main simulation), then visualize each
# with PCoA so readers have a concrete geometric reference for what a scale
# effect vs. a location effect looks like, before interpreting the ABCD PCoA
# plot in the application section.

suppressPackageStartupMessages({
  library(MASS)
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
})

project_dir <- normalizePath(getwd())
setwd(project_dir)
source("functions_UGEE3.R")

out_dir <- file.path(project_dir, "simulation", "simresult_revision", "R3C5_scale_location_pcoa")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

simConfig <- list(
  mu_d = 0,
  se_d = 0.2,
  pdim = 4,
  ndist = 3
)

nsub <- 200
prob <- 0.5
set.seed(20260725)

generate_pcoa_data <- function(beta, seed) {
  set.seed(seed)
  group <- delta_w(nsub, prob)
  W <- group$W
  delta_22 <- group$delta_W22
  delta_12 <- group$delta_W12

  residual_mats <- mat_res(nsub, mu_d = simConfig$mu_d, se_d = simConfig$se_d,
                           within_rho = 0, between_rho = 0, pdim = simConfig$pdim,
                           ndist = simConfig$ndist)
  res <- residual_mats$distance_list_ori
  c_p <- residual_mats$c_p

  Glist <- lapply(1:simConfig$ndist, function(i) {
    exp(beta[1] + beta[4] * delta_22 + beta[5] * delta_12 +
          as.matrix(res[[i]]) - c_p)
  })
  Y <- Reduce("+", Glist) / simConfig$ndist
  diag(Y) <- 0

  pcoa <- cmdscale(Y, k = 2, eig = TRUE, add = TRUE)
  pts <- as.data.frame(pcoa$points)
  colnames(pts) <- c("V1", "V2")
  pe <- 100 * pcoa$eig / sum(pcoa$eig)
  pts$Group <- factor(W, levels = c(1, 2), labels = c("Group A", "Group B"))
  list(pts = pts, pe = pe)
}

# Pure scale effect: beta[4] != 0 (within-group / same-group-pair term),
# beta[5] = 0 (no location shift), matching Subcategory == "Scale" in the
# main simulation's scenario table.
scale_beta <- c(0.00, 0.00, 0.00, 0.60, 0.00, 0.00, 0.00, 0.00, 0.00)
# Pure location effect: beta[5] != 0 (between-group-pair term), beta[4] = 0,
# matching Subcategory == "Location".
location_beta <- c(0.00, 0.00, 0.00, 0.00, 0.60, 0.00, 0.00, 0.00, 0.00)

scale_res <- generate_pcoa_data(scale_beta, seed = 1)
location_res <- generate_pcoa_data(location_beta, seed = 2)

make_plot <- function(res, title) {
  ggplot(res$pts, aes(x = V1, y = V2, color = Group)) +
    geom_point(alpha = 0.6, size = 1.8) +
    stat_ellipse(level = 0.68, linewidth = 0.8) +
    labs(x = sprintf("PCo1 (%.1f%%)", res$pe[1]),
        y = sprintf("PCo2 (%.1f%%)", res$pe[2]),
        title = title) +
    theme_bw() +
    theme(legend.title = element_blank())
}

p_scale <- make_plot(scale_res, "Scale-only effect")
p_location <- make_plot(location_res, "Location-only effect")

p_combined <- ggarrange(p_scale, p_location, ncol = 2, common.legend = TRUE, legend = "bottom")
p_combined <- annotate_figure(
  p_combined,
  top = grid::textGrob("Illustrative PCoA patterns for scale vs. location effects (n=200)",
                       gp = grid::gpar(fontface = "bold", fontsize = 13))
)

ggsave(file.path(out_dir, "scale_location_pcoa.jpg"), plot = p_combined,
      width = 9, height = 4.2, dpi = 600)
ggsave(file.path(project_dir, "Multi-modality-manuscript", "scale_location_pcoa.jpg"),
      plot = p_combined, width = 9, height = 4.2, dpi = 600)

message("Saved scale_location_pcoa.jpg")
