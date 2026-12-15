#!/usr/bin/env Rscript
# Builds the corrected Figure 1 (power_4plots.pdf) and Table S2
# (beta_bias_resi_independent.csv) from the refixed Independent-branch
# results produced by rerun_math003_independent.R, mirroring the plotting/
# table code in simulation_revision.Rmd exactly (just filtered to
# Within_correlation == "Independent" instead of "Moderate").

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(ggplot2)
  library(ggpubr)
})

project_dir <- normalizePath(getwd())
resultdir13 <- file.path(project_dir, "simulation", "simresult9_final")

sce_results1 <- readRDS(file.path(resultdir13, "sce_results1_independent_refixed.rds"))
colnames(sce_results1)[c(9, 18)] <- c("power_ugee1_omnibus", "power_ugee3_omnibus")

# ---- Table S2: bias and RESI for UGEE3 ----
beta_table <- sce_results1 %>%
  mutate(
    true_beta = case_when(
      Subcategory == "Null"                ~ I(list(rep(0, 5))),
      Subcategory == "Second"              ~ I(list(c(0,0.03,0.03,0,0))),
      Subcategory == "Both"                ~ I(list(c(0,0.03,0.05,0,0))),
      Subcategory == "Scale"               ~ I(list(c(0,0,0,0.02,0))),
      Subcategory == "Location"            ~ I(list(c(0,0,0,0,0.02))),
      Subcategory == "Second_And_Scale"    ~ I(list(c(0,0.03,0.03,0.02,0))),
      Subcategory == "Both_And_Scale"      ~ I(list(c(0,0.03,0.05,0.02,0))),
      Subcategory == "Second_And_Location" ~ I(list(c(0,0.03,0.03,0,0.02))),
      Subcategory == "Both_And_Location"   ~ I(list(c(0,0.03,0.05,0,0.02))),
      TRUE ~ I(list(rep(NA_real_, 5)))
    ),
    true_beta_ugee3 = map(true_beta, ~ .x[2:5]),
    beta_ugee3_trim = map(beta_ugee3, ~ .x[-1]),
    sigmabeta_ugee3_trim = map(sigmabeta_ugee3, ~ .x[-1]),
    bias_ugee3 = map2(beta_ugee3_trim, true_beta_ugee3, ~ round(.x - .y, 5)),
    resi_ugee3 = pmap(list(beta_ugee3_trim, sigmabeta_ugee3_trim, nsub),
                      ~ round((.x / .y) / sqrt(..3), 4))
  ) %>%
  select(Subcategory, nsub, bias_ugee3, resi_ugee3) %>%
  unnest_wider(bias_ugee3, names_sep = "_") %>%
  unnest_wider(resi_ugee3, names_sep = "_") %>%
  rename(
    bias_second_ugee3 = bias_ugee3_1, bias_both_ugee3 = bias_ugee3_2,
    bias_scale_ugee3 = bias_ugee3_3, bias_location_ugee3 = bias_ugee3_4,
    resi_second_ugee3 = resi_ugee3_1, resi_both_ugee3 = resi_ugee3_2,
    resi_scale_ugee3 = resi_ugee3_3, resi_location_ugee3 = resi_ugee3_4
  ) %>%
  mutate(Subcategory = factor(Subcategory,
    levels = c("Null", "Scale", "Location", "Second", "Both", "Second_And_Scale",
              "Second_And_Location", "Both_And_Scale", "Both_And_Location"),
    labels = c("Null", "Scale", "Location", "Second", "Both", "Second + Scale",
              "Second + Location", "Both + Scale", "Both + Location"))) %>%
  arrange(Subcategory, nsub)

write.csv(beta_table, file.path(resultdir13, "beta_bias_resi_independent_refixed.csv"), row.names = FALSE)
message("Wrote beta_bias_resi_independent_refixed.csv")
print(beta_table, digits = 4)

# ---- Figure 1: power_4plots.pdf ----
subcat_levels <- c("Null", "Second", "Both", "Scale", "Location",
                   "Second_And_Scale", "Second_And_Location",
                   "Both_And_Scale", "Both_And_Location")

power_interest <- c("power_dempster", "power_pc",
                    "power_ugee1_scale", "power_ugee1_location", "power_ugee1_omnibus",
                    "power_ugee3_second", "power_ugee3_both",
                    "power_ugee3_scale", "power_ugee3_location",
                    "power_ugee3_second_scale", "power_ugee3_second_location",
                    "power_ugee3_both_scale", "power_ugee3_both_location",
                    "power_ugee3_omnibus")

plotdata <- sce_results1 %>% select(DifferenceType, Subcategory, nsub, all_of(power_interest)) %>%
  pivot_longer(cols = starts_with("power_"), names_to = "label", values_to = "power", names_prefix = "power_")

summary_data <- plotdata %>%
  group_by(nsub, DifferenceType, Subcategory, label) %>%
  summarize(power = mean(power, na.rm = TRUE), .groups = "drop")
summary_data$DifferenceType <- relevel(as.factor(summary_data$DifferenceType), ref = "Null")

filtered_data <- summary_data %>%
  mutate(Subcategory = factor(Subcategory, levels = subcat_levels)) %>%
  filter((Subcategory == "Null") |
         (Subcategory == "Second" & label %in% c("dempster", "pc", "ugee1_omnibus", "ugee3_second", "ugee3_omnibus")) |
         (Subcategory == "Both" & label %in% c("dempster", "pc", "ugee1_omnibus", "ugee3_both","ugee3_omnibus")) |
         (Subcategory == "Scale" & label %in% c("dempster", "pc", "ugee1_scale", "ugee1_omnibus",
                                                 "ugee3_scale", "ugee3_omnibus")) |
         (Subcategory == "Location" & label %in% c("dempster", "pc", "ugee1_location", "ugee1_omnibus",
                                                 "ugee3_location", "ugee3_omnibus")) |
         (Subcategory == "Second_And_Scale" & label %in% c("dempster", "pc", "ugee1_scale","ugee1_omnibus",
                                                 "ugee3_second_scale", "ugee3_omnibus")) |
         (Subcategory == "Second_And_Location" & label %in% c("dempster", "pc", "ugee1_location", "ugee1_omnibus",
                                                 "ugee3_second_location", "ugee3_omnibus")) |
         (Subcategory == "Both_And_Scale" & label %in% c("dempster", "pc", "ugee1_scale","ugee1_omnibus",
                                                 "ugee3_both_scale", "ugee3_omnibus")) |
         (Subcategory == "Both_And_Location" & label %in% c("dempster", "pc", "ugee1_location", "ugee1_omnibus",
                                                 "ugee3_both_location","ugee3_omnibus")))

colors_logical <- c(
  "dempster" = "#e41a1c", "pc" = "#ff7f00",
  "ugee1_omnibus" = "#377eb8", "ugee3_omnibus" = "#4daf4a",
  "ugee1_scale" = "#377eb8", "ugee1_location" = "#377eb8",
  "ugee3_second" = "#4daf4a", "ugee3_both" = "#4daf4a",
  "ugee3_scale" = "#4daf4a", "ugee3_location" = "#4daf4a",
  "ugee3_second_scale" = "#984ea3", "ugee3_second_location" = "#984ea3",
  "ugee3_both_scale" = "#984ea3", "ugee3_both_location" = "#984ea3"
)
linetypes_logical <- c(
  "dempster" = "solid", "pc" = "solid",
  "ugee1_omnibus" = "solid", "ugee3_omnibus" = "solid",
  "ugee1_scale" = "dashed", "ugee1_location" = "dotted",
  "ugee3_second" = "dashed", "ugee3_both" = "dotted",
  "ugee3_scale" = "dashed", "ugee3_location" = "dotted",
  "ugee3_second_scale" = "dashed", "ugee3_second_location" = "dotted",
  "ugee3_both_scale" = "dashed", "ugee3_both_location" = "dotted"
)
label_names_grouped <- c(
  "dempster" = "SiMMR-D", "pc" = "SiMMR-PC",
  "ugee1_omnibus" = "UGEE-Uni (Omnibus)", "ugee1_scale" = "UGEE-Uni (Scale)",
  "ugee1_location" = "UGEE-Uni (Location)",
  "ugee3_omnibus" = "UGEE-Multi (Omnibus)", "ugee3_second" = "UGEE-Multi (Second)",
  "ugee3_both" = "UGEE-Multi (Both)", "ugee3_scale" = "UGEE-Multi (Scale)",
  "ugee3_location" = "UGEE-Multi (Location)",
  "ugee3_second_scale" = "UGEE-Multi (Second+Scale)",
  "ugee3_second_location" = "UGEE-Multi (Second+Location)",
  "ugee3_both_scale" = "UGEE-Multi (Both+Scale)",
  "ugee3_both_location" = "UGEE-Multi (Both+Location)"
)
factor_levels <- c("dempster", "pc",
                   "ugee1_omnibus", "ugee1_scale", "ugee1_location",
                   "ugee3_omnibus", "ugee3_second", "ugee3_both", "ugee3_scale", "ugee3_location",
                   "ugee3_second_scale", "ugee3_second_location", "ugee3_both_scale",
                   "ugee3_both_location")

filtered_data$label <- factor(filtered_data$label, levels = factor_levels)
filtered_data$Subcategory <- gsub("_And_", " + ", as.character(filtered_data$Subcategory))
filtered_data <- filtered_data %>%
  mutate(
    Subcategory = case_when(
      DifferenceType == "Modality" ~ factor(Subcategory, levels = c("Second", "Both")),
      DifferenceType == "Group" ~ factor(Subcategory, levels = c("Scale", "Location")),
      DifferenceType == "Modality_And_Group" ~ factor(Subcategory,
                                                    levels = c("Second + Scale", "Second + Location",
                                                               "Both + Scale", "Both + Location")),
      TRUE ~ as.factor(Subcategory)
    )
  )

plotlist_logical <- list()
type <- unique(sce_results1$DifferenceType)
type <- c("Null", setdiff(type, "Null"))  # ensure Null (Type I error) is panel 1

for (i in 1:4) {
  type_i <- type[i]
  if (i == 1) {
    plotlist_logical[[i]] <- ggplot(
      subset(filtered_data, DifferenceType == type_i),
      aes(x = nsub, y = power, color = label, linetype = label)) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 1.5) +
      geom_abline(intercept = 0.05, slope = 0, color = "black", lty = "dashed", alpha = 0.7) +
      theme_bw() +
      labs(title = "(1) Type I Error Control", y = "Type I Error Rate", x = "Sample Size",
          color = "Method", linetype = "Method") +
      scale_x_continuous(breaks = c(50,75, 100, 150, 200)) +
      scale_color_manual(values = colors_logical, labels = label_names_grouped) +
      scale_linetype_manual(values = linetypes_logical, labels = label_names_grouped) +
      theme(legend.position = "top", legend.text = element_text(size = 11),
           legend.title = element_text(size = 12, face = "bold"),
           plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
           axis.title = element_text(size = 12), axis.text = element_text(size = 10),
           legend.key.width = unit(1.2, "cm"), legend.key.height = unit(0.4, "cm"),
           legend.margin = margin(5,5,5,5), legend.box.margin = margin(5,5,5,5),
           legend.direction = "horizontal", legend.box = "horizontal") +
      guides(color = guide_legend(nrow = 3, byrow = FALSE, override.aes = list(linewidth = 1.5), order = 1),
            linetype = guide_legend(nrow = 3, byrow = FALSE, order = 1))
  } else {
    plotlist_logical[[i]] <- ggplot(
      subset(filtered_data, DifferenceType == type_i),
      aes(x = nsub, y = power, color = label, linetype = label)) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 1.2) +
      theme_bw() +
      facet_grid(~ Subcategory, scales = "free_x", space = "free_x") +
      labs(title = case_when(i == 2 ~ "(2) Modality Effect", i == 3 ~ "(3) Group Effect",
                             i == 4 ~ "(4) Modality + Group Effect"),
          y = "Power", x = "Sample Size", color = "Method", linetype = "Method") +
      scale_x_continuous(breaks = c(50, 75, 100, 150, 200)) +
      scale_y_continuous(limits = c(0, 1)) +
      scale_color_manual(values = colors_logical, labels = label_names_grouped) +
      scale_linetype_manual(values = linetypes_logical, labels = label_names_grouped) +
      theme(legend.position = "none", plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
           axis.title = element_text(size = 12), axis.text = element_text(size = 10),
           strip.text = element_text(size = 11, face = "bold"))
  }
}

final_plot_logical <- ggarrange(plotlist = plotlist_logical, ncol = 2, nrow = 2,
                               common.legend = TRUE, legend = "top",
                               labels = c("A", "B", "C", "D"), label.x = 0, label.y = 1,
                               font.label = list(size = 14, face = "bold"))

ggsave(file.path(resultdir13, "power_4plots_refixed.pdf"), final_plot_logical, width = 15, height = 7, dpi = 600)
message("Wrote power_4plots_refixed.pdf")
