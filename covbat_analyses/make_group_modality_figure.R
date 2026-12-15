#!/usr/bin/env Rscript
# Regenerates the group-by-modality effect visualization (R3C5 figure) using
# the CovBat-harmonized group x modality interaction model, replacing the
# non-harmonized version now that CovBat is the primary analysis.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

project_dir <- normalizePath(getwd())
output_dir <- file.path(project_dir, "covbat_analyses", "outputs")
manuscript_dir <- file.path(project_dir, "Multi-modality-manuscript")

get_p <- function(model, terms, ndigit = 3) {
  sapply(terms, function(i) {
    round(
      1 - pchisq(
        t(model$theta[i]) %*% solve(model$Sigma_theta[i, i]) %*% model$theta[i],
        df = 1
      ),
      ndigit
    )
  })
}

modality_results <- readRDS(file.path(output_dir, "UGEE3_modality_group_covbat.rds"))
nsub <- 8543  # full ABCD analytic sample size, matches sample_data100_covbat$s_sample

# Terms 10:13 correspond to the four modality-by-scale/location interaction
# coefficients (theta[1] is the intercept), matching the corrected indexing
# used in make_covbat_tables.R (terms <- 2:13, so row 9 of that table maps to
# theta[10], ..., row 12 maps to theta[13]).
inter_terms <- 10:13
inter_labels <- c("SA-CT x Scale", "SA-CT x Location", "FC-CT x Scale", "FC-CT x Location")

build_df <- function(model, working) {
  # sigma_theta stores variances; SE = sqrt(sigma_theta), matching the
  # corrected formula used in make_covbat_tables.R.
  es <- model$theta[inter_terms] / sqrt(model$sigma_theta[inter_terms]) / sqrt(nsub)
  pv <- get_p(model, inter_terms)
  data.frame(
    Term = factor(inter_labels, levels = inter_labels),
    EffectSize = es,
    p = pv,
    Working = working
  )
}

df <- bind_rows(
  build_df(modality_results$ugee3_indep_modality, "Independent"),
  build_df(modality_results$ugee3_corr_modality, "Correlated")
)

# None of the four terms are significant at p<0.05 under CovBat harmonization,
# so a single color is used rather than coding by significance; a horizontal
# segment from 0 to each point (lollipop style) makes each estimate's
# magnitude and direction legible instead of a bare floating dot.
p <- ggplot(df, aes(x = Term, y = EffectSize)) +
  geom_segment(aes(x = Term, xend = Term, y = 0, yend = EffectSize),
              color = "steelblue", linewidth = 0.8) +
  geom_point(size = 3, color = "steelblue") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  facet_wrap(~Working) +
  labs(x = NULL, y = "Corrected standardized effect size",
      title = "Group x modality effects (CovBat-harmonized)",
      subtitle = "None of the four interaction terms reached significance at p<0.05") +
  coord_flip() +
  theme_bw()

ggsave(file.path(manuscript_dir, "r3c5_group_by_modality_effects_covbat.png"),
      plot = p, width = 7.5, height = 4.5, dpi = 600)

message("Saved r3c5_group_by_modality_effects_covbat.png")
