#!/usr/bin/env Rscript

# ============================================================
# AP-1 CUT&Tag MA plots: FOS, FOSL2 and JUN
#
# All three factors use the same workflow: read DESeq2 results, filter valid peaks,
# construct log2(baseMean + 1) coordinates, draw smoothScatter, and overlay
# differential peaks with change != stable. Paths are resolved relative to this
# script, so the current working directory is not required.
# ============================================================

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) == 0L) {
  stop("Please run this file with Rscript so that its location can be detected.")
}
script_path <- sub("^--file=", "", file_arg[1])
script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
project_dir <- normalizePath(file.path(script_dir, "../.."), mustWork = TRUE)
output_dir <- script_dir

# For each factor, configure only the input file, density colors, point color,
# and output filename stem.
factor_cfg <- list(
  FOS = list(
    result_file = file.path(project_dir, "FOS", "diff_peak_gc_vs_ov_standard_DESeq2",
                            "DESeq2_standard_diff_peaks_ov_vs_gc_all.csv"),
    density_ramp = c("white", "#F8F6FC", "#E0D5F5", "#B39DDB", "#7B4FA1", "#4A1486"),
    point_color = "#5a406e",
    output_stem = "FOS_MAplot_smoothScatter_DESeq2_sig_peaks_purple"
  ),
  FOSL2 = list(
    result_file = file.path(project_dir, "FOSL2", "diff_peak_gc_vs_ov_standard_DESeq2",
                            "DESeq2_standard_diff_peaks_ov_vs_gc_all.csv"),
    density_ramp = c("white", "#f3fcf5", "#e5f8ea", "#d0f0d9", "#a8e0b8", "#6bcb8a", "#2fb35c", "#08732e"),
    point_color = "#42744f",
    output_stem = "FOSL2_MAplot_smoothScatter_DESeq2_sig_peaks_green"
  ),
  JUN = list(
    result_file = file.path(project_dir, "JUN", "diff_peak_gc_vs_ov_standard_DESeq2",
                            "DESeq2_standard_diff_peaks_ov_vs_gc_all.csv"),
    density_ramp = c("white", "#F5F7FA", "#DCE3EB", "#A8B5C5", "#6B7A90", "#37465A"),
    point_color = "#282d35",
    output_stem = "JUN_MAplot_smoothScatter_DESeq2_sig_peaks_grayblue"
  )
)

xlim_use <- c(3, 12)
ylim_use <- c(-7.5, 7.5)
nbin_use <- 512

make_ma_plot <- function(factor_name, cfg) {
  if (!file.exists(cfg$result_file)) {
    stop("Result file not found for ", factor_name, ": ", cfg$result_file)
  }

  message("\n========== ", factor_name, " ==========")
  all_df <- read.csv(cfg$result_file, check.names = FALSE,
                     stringsAsFactors = FALSE)
  required_cols <- c("baseMean", "log2FoldChange", "padj", "change")
  missing_cols <- setdiff(required_cols, colnames(all_df))
  if (length(missing_cols) > 0L) {
    stop(factor_name, ": missing required columns: ",
         paste(missing_cols, collapse = ", "))
  }

  # Apply the same valid-data filtering rule to all three factors.
  all_df$baseMean <- as.numeric(all_df$baseMean)
  all_df$log2FoldChange <- as.numeric(all_df$log2FoldChange)
  keep <- !is.na(all_df$baseMean) &
    !is.na(all_df$log2FoldChange) &
    is.finite(all_df$baseMean) &
    is.finite(all_df$log2FoldChange) &
    all_df$baseMean > 0
  all_df <- all_df[keep, , drop = FALSE]
  all_df$log_concentration <- log2(all_df$baseMean + 1)
  sig_df <- all_df[all_df$change != "stable", , drop = FALSE]

  x <- all_df$log_concentration
  y <- all_df$log2FoldChange
  x_sig <- sig_df$log_concentration
  y_sig <- sig_df$log2FoldChange
  message("All peaks: ", length(x), "; significant peaks: ", length(x_sig))
  print(table(all_df$change, useNA = "ifany"))

  draw_plot <- function(device) {
    if (device == "png") {
      png(file.path(output_dir, paste0(cfg$output_stem, ".png")),
          width = 1600, height = 1200, res = 200)
    } else {
      # cairo_pdf embeds a TrueType font for compatibility with Adobe Acrobat/Illustrator.
      grDevices::cairo_pdf(file.path(output_dir, paste0(cfg$output_stem, ".pdf")),
                           width = 8, height = 6, family = "DejaVu Sans")
    }
    on.exit(dev.off(), add = TRUE)
    par(mar = c(5, 5, 3, 2), family = "DejaVu Sans")
    smoothScatter(x = x, y = y, nrpoints = 0, nbin = nbin_use,
                  colramp = colorRampPalette(cfg$density_ramp),
                  xlim = xlim_use, ylim = ylim_use,
                  xlab = "log concentration", ylab = "log Fold Change",
                  main = "MA plot")
    points(x = x_sig, y = y_sig, pch = 16, cex = 0.35,
           col = cfg$point_color)
  }

  draw_plot("png")
  draw_plot("pdf")
}

for (factor_name in names(factor_cfg)) {
  make_ma_plot(factor_name, factor_cfg[[factor_name]])
}

message("\nAll FOS/FOSL2/JUN MA plots completed.")
