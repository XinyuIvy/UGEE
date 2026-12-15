new <- read.csv("simulation/simresult9_final/beta_bias_resi_independent_refixed.csv")
new <- new[new$nsub %in% c(50, 100, 150, 200), ]

order_levels <- c("Null", "Second", "Both", "Scale", "Location",
                  "Second + Scale", "Second + Location",
                  "Both + Scale", "Both + Location")
new$Subcategory <- factor(new$Subcategory, levels = order_levels)
new <- new[order(new$Subcategory, new$nsub), ]

fmt <- function(bias, resi) sprintf("%.4f (%.4f)", bias, resi)

for (subcat in order_levels) {
  d <- new[new$Subcategory == subcat, ]
  cat(sprintf("\\multirow{4}{*}{%s}\n", subcat))
  for (i in seq_len(nrow(d))) {
    row <- d[i, ]
    cat(sprintf(" & %d  & %s & %s & %s & %s \\\\\n",
               row$nsub,
               fmt(row$bias_second_ugee3, row$resi_second_ugee3),
               fmt(row$bias_both_ugee3, row$resi_both_ugee3),
               fmt(row$bias_scale_ugee3, row$resi_scale_ugee3),
               fmt(row$bias_location_ugee3, row$resi_location_ugee3)))
  }
  cat("\\midrule\n\n")
}
