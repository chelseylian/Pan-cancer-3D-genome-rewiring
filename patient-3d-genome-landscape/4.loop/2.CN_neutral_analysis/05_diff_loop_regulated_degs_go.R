#!/usr/bin/env Rscript

# Run the canonical GO enrichment step for 100-kb HiNT CN-neutral loop DEGs.
arguments <- commandArgs(trailingOnly = FALSE)
file_argument <- grep("^--file=", arguments, value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_argument[[1]]))
script_dir <- dirname(script_path)
canonical_script <- file.path(
  dirname(script_dir),
  "1.CNV_correction",
  "05_run_go_enrichment.R"
)

source(canonical_script, chdir = FALSE)
