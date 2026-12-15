# Multimodal distance regression for neuroimaging

This repository contains the July 2026 analysis code for *Multi-modal and multi-region distance model for neuroimaging: Application to ABCD study*. It is a historical snapshot. Figure and table numbers below refer to that version. The ongoing second revision includes changes to simulations and inference that are not part of this snapshot.

## Getting started

Run the R scripts from the repository root. The original machine-specific paths have been replaced with relative paths. Packages are listed at the start of each script. The Rcpp routines require a C++ toolchain.

To check a helper function without participant data, run the following in R.

```r
source("functions_UGEE3.R")
C <- generate_contrast_matrix(3)
print(C)
```

The ABCD workflow requires authorized access to separately prepared study inputs, including `ABCD_datasets.RData`. Some plotting scripts read intermediate files created by earlier analysis steps. No participant data, model objects, or simulation outputs are distributed here.

## Files

- `functions_UGEE3.R`: R helper functions shared by the simulation and
  ABCD analysis code (data-generating mechanisms, working-correlation
  construction, Wald-statistic helpers, etc.).
- `simulation_revision.R`: main simulation driver, including the primary
  Type I error/power scenarios (Figures 1-3) and the reviewer-response
  sensitivity simulations (heavy-tailed noise, subject-level bootstrap
  calibration).
- `simulation_scale_location_pcoa.R`: illustrative simulation showing the
  PCoA signature of a pure scale effect versus a pure location effect.
- `rerun_math003_independent.R`: re-runs the Within_correlation ==
  "Independent" branch of the main simulation (Figure 1 / Table S2) after
  fixing the bias-correction coefficient bug in `mat_res()` (the closed-form
  series used `(2*se_d^2)^(m/2)` where it should use `(4*se_d^2)^(m/2)`).
  The "Moderate" (within_rho=0.8) branch does not use this closed form and
  is unaffected.
- `finish_math003_figure_table.R`: builds the corrected Figure 1
  (`power_4plots.pdf`) and Table S2 from the output of
  `rerun_math003_independent.R`.
- `format_table_s2.R`: prints Table S2 rows formatted for pasting into the
  manuscript LaTeX table.
- `ABCD/Analysis4.qmd`: original (non-harmonized) ABCD analysis workflow —
  exploratory PCoA/PCA/distance-correlation analysis, the SiMMR-vs-UGEE
  10%-subsample comparison, the main UGEE model fits, and the group x
  modality interaction model.
- `ABCD/ugee1_general_V3.cpp`, `ABCD/ugee3_general_V3.cpp`, and
  `UGEE1 Test/chisq_stat.cpp`: C++ routines called from the R analysis code.
- `covbat_analyses/`: CovBat site-harmonization pipeline and the resulting
  primary ABCD analysis.
  - `run_covbat_analyses.R`: harmonizes each modality-specific feature
    matrix with CovBat and fits the main-effect, group x CBCL, and group x
    modality models on the full ABCD sample (two-group and four-group).
  - `make_covbat_tables.R`: regenerates the result tables from the fitted
    model objects with corrected standard-error/effect-size formulas.
  - `run_covbat_supplementary.R`: rebuilds the 10% subsample from the
    CovBat-harmonized distances and regenerates the PCoA plots, distance-
    correlation heatmap, PCA scree plot, and SiMMR-vs-UGEE comparison.
  - `finish_table1_covbat.R`: assembles the SiMMR/UGEE comparison table
    from the objects saved by `run_covbat_supplementary.R`.
  - `make_group_modality_figure.R`: builds the group x modality effect
    visualization from the CovBat-harmonized model fit.
  - `format_covbat_tables.R`: prints formatted table rows for pasting into
    the manuscript LaTeX tables.
  - `redo_pcoa_with_ellipses.R`: regenerates the two ABCD PCoA figures with
    a 68% data ellipse per group, reusing the cached 10% CovBat-harmonized
    subsample built by `run_covbat_supplementary.R`.
