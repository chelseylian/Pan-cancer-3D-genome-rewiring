# =========================
# =========================



suppressPackageStartupMessages({
  library(BiocParallel)
  library(data.table)
  library(HiCDCPlus)
  library(GenomicInteractions)
  library(S4Vectors)
  library(GenomeInfoDb)
  library(BiocGenerics)
})

options(HiCDCPlus.juicer_jar = "software/juicer_tools.jar")
register(MulticoreParam(workers = 16))

# =========================
# =========================
local_download_juicer <- function() {
  cache_dir <- rappdirs::user_cache_dir(appname = "HiCDCPlus")

  opt_path <- getOption("HiCDCPlus.juicer_jar", default = NULL)
  env_path <- Sys.getenv("HICDCPLUS_JUICER_JAR", unset = "")
  default_local1 <- file.path(cache_dir, "juicer_tools.jar")
  default_local2 <- list.files(
    cache_dir,
    pattern = "juicer_tools\\.jar$",
    full.names = TRUE
  )

  candidate_paths <- unique(c(
    if (!is.null(opt_path) && nzchar(opt_path)) path.expand(opt_path) else character(0),
    if (nzchar(env_path)) path.expand(env_path) else character(0),
    default_local1,
    default_local2
  ))

  candidate_paths <- candidate_paths[file.exists(candidate_paths)]

  if (length(candidate_paths) > 0) {
    jarpath <- normalizePath(candidate_paths[1], winslash = "/", mustWork = TRUE)
    message("Using local Juicer Tools JAR: ", jarpath)
    return(jarpath)
  }

  stop(
    "Local juicer_tools.jar was not found.\n",
    "Place it at ~/.cache/HiCDCPlus/juicer_tools.jar\n",
    "or set options(HiCDCPlus.juicer_jar='software/juicer_tools.jar')"
  )
}

assignInNamespace(
  x = ".download_juicer",
  value = local_download_juicer,
  ns = "HiCDCPlus"
)

HiCDCPlus:::.download_juicer()

# =========================
# =========================
outdir <- "results/patient-3d-genome-landscape/4.loop/diffloop/diffloop_output_10kb"
final_output_dir <- file.path(outdir, "diff_analysis_consensus")
tmp_root_dir <- file.path(outdir, "tmp_hicdcdiff_consensus")

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(final_output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tmp_root_dir, showWarnings = FALSE, recursive = TRUE)

setwd(outdir)

q_cutoff_single <- 0.05
q_cutoff_diff   <- 0.05
logfc_cutoff    <- 0.585
min_samples_sig <- 7

test_chrs <- c(
  "chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10",
  "chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20",
  "chr21","chr22","chrX"
)

#test_chrs <- c("chr22")

# =========================
# =========================
write_gi_list_by_chr <- function(gi_list, out_file, pvalue_cutoff = NULL, buffMB = 128) {
  chr_names <- names(gi_list)
  first_write <- TRUE

  if (file.exists(out_file)) file.remove(out_file)

  for (chr in chr_names) {
    gi <- gi_list[[chr]]

    if (!is.null(pvalue_cutoff)) {
      if ("pvalue" %in% names(S4Vectors::mcols(gi))) {
        keep <- !is.na(gi$pvalue) & gi$pvalue <= pvalue_cutoff
        gi <- gi[keep]
      }
    }

    if (length(gi) == 0) {
      message("Skipping empty chromosome: ", chr)
      next
    }

    a1 <- anchors(gi, type = "first")
    a2 <- anchors(gi, type = "second")
    mc <- as.data.frame(S4Vectors::mcols(gi))

    dt <- data.table(
      seqnames1 = as.character(GenomeInfoDb::seqnames(a1)),
      start1    = BiocGenerics::start(a1),
      end1      = BiocGenerics::end(a1),
      seqnames2 = as.character(GenomeInfoDb::seqnames(a2)),
      start2    = BiocGenerics::start(a2),
      end2      = BiocGenerics::end(a2)
    )

    if (ncol(mc) > 0) {
      dt <- cbind(dt, as.data.table(mc))
    }

    fwrite(
      dt,
      file = out_file,
      sep = "\t",
      quote = FALSE,
      append = !first_write,
      col.names = first_write,
      na = "NA",
      buffMB = buffMB
    )

    message("Written: ", chr, " (", nrow(dt), " rows)")
    first_write <- FALSE

    rm(gi, a1, a2, mc, dt)
    gc()
  }

  message("Writing completed: ", out_file)
}

# =========================
# =========================
extract_sig_indices <- function(gi_list, q_cutoff = 0.05) {
  res <- vector("list", length(gi_list))
  nm <- names(gi_list)

  for (i in seq_along(gi_list)) {
    gi <- gi_list[[i]]

    if (!"pvalue" %in% names(S4Vectors::mcols(gi))) {
      res[[i]] <- NULL
      next
    }

    keep <- !is.na(gi$pvalue) & gi$pvalue <= q_cutoff
    gi_sig <- gi[keep]

    if (length(gi_sig) == 0) {
      res[[i]] <- NULL
      next
    }

    dt <- as.data.table(as.data.frame(gi_sig))[, .(
      chr = as.character(seqnames1),
      startI = as.integer(start1),
      startJ = as.integer(start2)
    )]
    res[[i]] <- unique(dt)

    rm(gi, gi_sig, dt)
    gc()
  }

  names(res) <- nm
  res
}

# =========================
# log2FC = log2(cancer / control)
#   log2fc > 0 -> cancer_higher
#   log2fc < 0 -> control_higher
# =========================
merge_and_filter_chr_files <- function(
    files = NULL,
    input_dir = NULL,
    pattern = ".*chr.*\\.txt(\\.gz)?$",
    output_prefix = "diff_23chr_merged",
    pvalue_col = "pvalue",
    logfc_col = c("log2fc", "log2FoldChange"),
    q_cutoff = 0.05,
    logfc_cutoff = 0.585,
    output_dir = input_dir
) {
  if (is.null(files)) {
    if (is.null(input_dir)) {
      stop("Either files or input_dir must be provided.")
    }
    files <- list.files(input_dir, pattern = pattern, full.names = TRUE)
  }

  files <- unique(files[file.exists(files)])

  if (length(files) == 0) {
    stop("No chromosome files were found.")
  }

  if (is.null(output_dir)) {
    stop("output_dir cannot be NULL.")
  }

  chr_order <- c(paste0("chr", 1:22), "chrX", "chrY", "chrM")
  file_base <- basename(files)

  get_chr_rank <- function(x) {
    chr_hit <- sub(".*(chr[0-9XYM]+).*", "\\1", x)
    m <- match(chr_hit, chr_order)
    ifelse(is.na(m), Inf, m)
  }

  files <- files[order(get_chr_rank(file_base), file_base)]

  dt_list <- lapply(files, function(f) {
    message("Reading differential result: ", f)
    dt <- fread(f)
    dt[, source_file := basename(f)]
    dt
  })

  merged_dt <- rbindlist(dt_list, use.names = TRUE, fill = TRUE)

  logfc_name <- logfc_col[logfc_col %in% colnames(merged_dt)][1]

  if (is.na(logfc_name) || length(logfc_name) == 0) {
    stop("The logFC column was not found. Available columns:\n",
         paste(colnames(merged_dt), collapse = ", "))
  }

  if (!(pvalue_col %in% colnames(merged_dt))) {
    stop("The p-value column was not found: ", pvalue_col)
  }

  merged_dt[, (pvalue_col) := as.numeric(get(pvalue_col))]
  merged_dt[, (logfc_name) := as.numeric(get(logfc_name))]

  sig_dt <- merged_dt[
    !is.na(get(pvalue_col)) &
      !is.na(get(logfc_name)) &
      get(pvalue_col) <= q_cutoff &
      abs(get(logfc_name)) >= logfc_cutoff
  ]

  cancer_higher_dt <- merged_dt[
    !is.na(get(pvalue_col)) &
      !is.na(get(logfc_name)) &
      get(pvalue_col) <= q_cutoff &
      get(logfc_name) >= logfc_cutoff
  ]

  control_higher_dt <- merged_dt[
    !is.na(get(pvalue_col)) &
      !is.na(get(logfc_name)) &
      get(pvalue_col) <= q_cutoff &
      get(logfc_name) <= -logfc_cutoff
  ]

  all_out  <- file.path(output_dir, paste0(output_prefix, ".all.txt.gz"))
  sig_out  <- file.path(output_dir, paste0(output_prefix, ".sig.txt.gz"))
  ca_out   <- file.path(output_dir, paste0(output_prefix, ".cancer_higher.txt.gz"))
  ctrl_out <- file.path(output_dir, paste0(output_prefix, ".control_higher.txt.gz"))

  fwrite(merged_dt,          all_out,  sep = "\t", quote = FALSE)
  fwrite(sig_dt,             sig_out,  sep = "\t", quote = FALSE)
  fwrite(cancer_higher_dt,   ca_out,   sep = "\t", quote = FALSE)
  fwrite(control_higher_dt,  ctrl_out, sep = "\t", quote = FALSE)

  message("Merged rows: ", nrow(merged_dt))
  message("Significant rows: ", nrow(sig_dt))
  message("Cancer-higher rows: ", nrow(cancer_higher_dt))
  message("Control-higher rows: ", nrow(control_higher_dt))

  return(list(
    all = merged_dt,
    sig = sig_dt,
    cancer_higher = cancer_higher_dt,
    control_higher = control_higher_dt,
    files = list(
      all = all_out,
      sig = sig_out,
      cancer_higher = ca_out,
      control_higher = ctrl_out
    )
  ))
}

# =========================
# =========================
check_single_sample_complete <- function(hic_files, output_dir, required_columns = c("pvalue", "seqnames1", "start1", "seqnames2", "start2")) {
  complete_samples <- character(0)
  missing_samples <- character(0)
  
  for (hic_file in hic_files) {
    sample_name <- sub("\\.hic$", "", basename(hic_file))
    output_file <- file.path(output_dir, paste0(sample_name, ".txt.gz"))
    
    if (file.exists(output_file) && file.size(output_file) > 0) {
      tryCatch({
        header <- system(paste("zcat", output_file, "| head -n 1"), intern = TRUE)
        if (length(header) > 0) {
          cols <- strsplit(header, "\t")[[1]]
          if (all(required_columns %in% cols)) {
            complete_samples <- c(complete_samples, sample_name)
            message("Sample already processed: ", sample_name)
            next
          } else {
            message("Sample file exists but lacks required columns: ", sample_name)
            message("  Missing columns: ", paste(setdiff(required_columns, cols), collapse = ", "))
            missing_samples <- c(missing_samples, sample_name)
          }
        } else {
          message("Sample file is empty: ", sample_name)
          missing_samples <- c(missing_samples, sample_name)
        }
      }, error = function(e) {
        message("Error reading sample file: ", sample_name, " - ", e$message)
        missing_samples <- c(missing_samples, sample_name)
      })
    } else {
      message("Sample not processed: ", sample_name)
      missing_samples <- c(missing_samples, sample_name)
    }
  }
  
  return(list(
    complete = complete_samples,
    missing = missing_samples,
    all_complete = length(missing_samples) == 0
  ))
}

# =========================
# =========================
bintolen_path <- file.path(outdir, "hg19_10kb_GATC_bintolen.txt.gz")

if (!file.exists(bintolen_path)) {
  message("Building features...")
  construct_features(
    output_path = file.path(outdir, "hg19_10kb_GATC"),
    gen = "Hsapiens",
    gen_ver = "hg19",
    sig = "GATC",
    bin_type = "Bins-uniform",
    binsize = 10000,
    chrs = test_chrs
  )
} else {
  message("Using existing bintolen file: ", bintolen_path)
}

if (!file.exists(bintolen_path)) {
  stop("The bintolen file was not found after feature construction: ", bintolen_path)
}

# =========================
# =========================
cancer_files <- c(
  "data/patient-3d-genome-landscape/hic/cancer/01_hg19.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/cancer/03_hg19.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/cancer/05_hg19.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/cancer/07_hg19.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/cancer/11_hg19.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/cancer/luad_cancer1.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/cancer/luad_cancer2.allValidPairs.hic"
)

control_files <- c(
  "data/patient-3d-genome-landscape/hic/control/02_hg19.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/control/04_hg19.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/control/06_hg19.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/control/08_hg19.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/control/12_hg19.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/control/luad_control1.allValidPairs.hic",
  "data/patient-3d-genome-landscape/hic/control/luad_control2.allValidPairs.hic"
)

cancer_files <- cancer_files[file.exists(cancer_files)]
control_files <- control_files[file.exists(control_files)]

message("Found ", length(cancer_files), " cancer .hic files")
message("Found ", length(control_files), " control .hic files")

if (length(cancer_files) == 0) stop("No cancer .hic files were found.")
if (length(control_files) == 0) stop("No control .hic files were found.")

hicfile_paths <- c(cancer_files, control_files)

# =========================
# =========================
message("======================================")
message("Checking existing single-sample results...")
message("======================================")

sample_status <- check_single_sample_complete(hicfile_paths, outdir)

if (sample_status$all_complete) {
  message("All samples have been processed; skipping single-sample analysis.")
  message("Completed samples: ", paste(sample_status$complete, collapse = ", "))
} else {
  if (length(sample_status$complete) > 0) {
    message("Processed samples (skipped): ", paste(sample_status$complete, collapse = ", "))
  }
  if (length(sample_status$missing) > 0) {
    message("Pending samples: ", paste(sample_status$missing, collapse = ", "))
  }
  
  message("======================================")
  message("Running single-sample HiCDCPlus for missing samples...")
  message("======================================")
}

samples_to_process <- sample_status$missing
if (length(samples_to_process) > 0) {
  sample_to_hic <- setNames(hicfile_paths, sub("\\.hic$", "", basename(hicfile_paths)))
  
  for (sample_name in samples_to_process) {
    hicfile_path <- sample_to_hic[sample_name]
    output_path <- file.path(outdir, paste0(sample_name, ".txt.gz"))
    
    message("======================================")
    message("Processing sample: ", sample_name)
    message("======================================")
    
    gi_list <- tryCatch({
      generate_bintolen_gi_list(
        bintolen_path = bintolen_path,
        gen = "Hsapiens",
        gen_ver = "hg19"
      )
    }, error = function(e) {
      stop("generate_bintolen_gi_list failed for ", sample_name, ": ", e$message)
    })
    
    gi_list <- tryCatch({
      add_hic_counts(gi_list, hic_path = hicfile_path)
    }, error = function(e) {
      stop("add_hic_counts failed for ", sample_name, ": ", e$message)
    })
    
    gi_list <- tryCatch({
      expand_1D_features(gi_list)
    }, error = function(e) {
      stop("expand_1D_features failed for ", sample_name, ": ", e$message)
    })
    
    gi_list <- tryCatch({
      set.seed(1010)
      HiCDCPlus(gi_list, ssize = 0.1)
    }, error = function(e) {
      stop("HiCDCPlus failed for ", sample_name, ": ", e$message)
    })
    
    write_gi_list_by_chr(gi_list, output_path, pvalue_cutoff = NULL, buffMB = 128)
    
    rm(gi_list)
    gc()
  }
}

# =========================
# =========================
message("======================================")
message("Loading existing single-sample results only...")
message("======================================")

index_dt_list <- list()

for (hic_file in hicfile_paths) {
  sample_name <- sub("\\.hic$", "", basename(hic_file))
  sample_file <- file.path(outdir, paste0(sample_name, ".txt.gz"))

  if (!file.exists(sample_file)) {
    stop("Single-sample result was not found: ", sample_file)
  }

  message("Reading: ", sample_file)
  dt <- fread(sample_file)

  req_cols <- c("pvalue", "seqnames1", "start1", "seqnames2", "start2")
  miss_cols <- setdiff(req_cols, colnames(dt))
  if (length(miss_cols) > 0) {
    stop("Required columns are missing from ", sample_file, ": ", paste(miss_cols, collapse = ", "))
  }

  dt[, pvalue := as.numeric(pvalue)]
  dt <- dt[!is.na(pvalue) & pvalue <= q_cutoff_single]

  if (nrow(dt) == 0) {
    message("No significant interactions in sample: ", sample_name)
    next
  }

  dt2 <- unique(dt[, .(
  chr = as.character(seqnames1),
  startI = as.integer(start1),
  startJ = as.integer(start2)
  )])

  dt2 <- dt2[startJ > startI]

  dt2[, sample := sample_name]
  index_dt_list[[sample_name]] <- dt2

  message("  Retained significant interactions: ", nrow(dt2))

  rm(dt, dt2)
  gc()
}

if (length(index_dt_list) == 0) {
  stop("No significant interactions were found in existing sample files.")
}

# =========================
# =========================
message("======================================")
message("Building the consensus interaction set...")
message("======================================")

index_dt_all <- rbindlist(index_dt_list, use.names = TRUE, fill = TRUE)

consensus_dt <- index_dt_all[, .(
  n_samples = uniqueN(sample)
), by = .(chr, startI, startJ)]

consensus_dt <- consensus_dt[n_samples >= min_samples_sig]
setorder(consensus_dt, chr, startI, startJ)

message("Total unique candidate interactions: ", uniqueN(index_dt_all, by = c("chr", "startI", "startJ")))
message("Consensus interactions (n_samples >= ", min_samples_sig, "): ", nrow(consensus_dt))

filter_file <- file.path(outdir, paste0("test_analysis_indices.consensus_ge", min_samples_sig, ".txt.gz"))
fwrite(consensus_dt[, .(chr, startI, startJ)], file = filter_file, sep = "\t", quote = FALSE)

consensus_count_file <- file.path(outdir, paste0("test_analysis_indices.consensus_ge", min_samples_sig, ".with_counts.txt.gz"))
fwrite(consensus_dt, file = consensus_count_file, sep = "\t", quote = FALSE)

message("Filter file saved to: ", filter_file)
message("Count file saved to: ", consensus_count_file)

rm(index_dt_all, consensus_dt, index_dt_list)
gc()

# =========================
# =========================
timestamp_tag <- format(Sys.time(), "%Y%m%d_%H%M%S")
temp_output_dir <- file.path(tmp_root_dir, paste0("hicdcdiff_consensus_ge", min_samples_sig, "_", timestamp_tag))
dir.create(temp_output_dir, showWarnings = FALSE, recursive = TRUE)

message("======================================")
message("Running hicdcdiff with the consensus filter...")
message("======================================")
message("Filter file: ", filter_file)

hicdcdiff_res <- tryCatch({
  res <- hicdcdiff(
    input_paths = list(
      control = control_files,
      cancer  = cancer_files
    ),
    filter_file = filter_file,
    output_path = temp_output_dir,
    fitType = "mean",
    binsize = 10000,
    diagnostics = TRUE
  )
  message("Differential analysis completed successfully")
  res
}, error = function(e) {
  message("Differential analysis error: ", e$message)
  stop(e)
})

# =========================
# =========================
message("======================================")
message("Merging and filtering results...")
message("======================================")

result_files <- hicdcdiff_res$outputpaths
result_files <- unique(result_files[file.exists(result_files)])

if (length(result_files) == 0) {
  stop("hicdcdiff completed, but no output result file was found.")
}

message("Detected ", length(result_files), " chromosome-level differential result files.")

merged_results <- merge_and_filter_chr_files(
  files = result_files,
  output_prefix = paste0("diff_23chr_merged.consensus_ge", min_samples_sig),
  pvalue_col = "pvalue",
  logfc_col = c("log2fc", "log2FoldChange"),
  q_cutoff = q_cutoff_diff,
  logfc_cutoff = logfc_cutoff,
  output_dir = temp_output_dir
)

# =========================
# =========================
message("======================================")
message("Copying merged results to the final directory...")
message("======================================")

copy_if_exists <- function(src, dst) {
  if (file.exists(src)) {
    ok <- file.copy(src, dst, overwrite = TRUE)
    if (!ok) stop("Failed to copy file: ", src, " -> ", dst)
  } else {
    warning("File does not exist; skipping copy: ", src)
  }
}

copy_if_exists(
  file.path(temp_output_dir, paste0("diff_23chr_merged.consensus_ge", min_samples_sig, ".all.txt.gz")),
  file.path(final_output_dir, paste0("diff_23chr_merged.consensus_ge", min_samples_sig, ".all.txt.gz"))
)
copy_if_exists(
  file.path(temp_output_dir, paste0("diff_23chr_merged.consensus_ge", min_samples_sig, ".sig.txt.gz")),
  file.path(final_output_dir, paste0("diff_23chr_merged.consensus_ge", min_samples_sig, ".sig.txt.gz"))
)
copy_if_exists(
  file.path(temp_output_dir, paste0("diff_23chr_merged.consensus_ge", min_samples_sig, ".cancer_higher.txt.gz")),
  file.path(final_output_dir, paste0("diff_23chr_merged.consensus_ge", min_samples_sig, ".cancer_higher.txt.gz"))
)
copy_if_exists(
  file.path(temp_output_dir, paste0("diff_23chr_merged.consensus_ge", min_samples_sig, ".control_higher.txt.gz")),
  file.path(final_output_dir, paste0("diff_23chr_merged.consensus_ge", min_samples_sig, ".control_higher.txt.gz"))
)

saveRDS(
  merged_results,
  file = file.path(final_output_dir, paste0("diff_23chr_merged.consensus_ge", min_samples_sig, "_results.rds"))
)
saveRDS(
  hicdcdiff_res,
  file = file.path(final_output_dir, paste0("hicdcdiff_raw_result.consensus_ge", min_samples_sig, ".rds"))
)

message("======================================")
message("Analysis completed.")
message("Consensus threshold: >= ", min_samples_sig, " samples")
message("Final results saved to: ", final_output_dir)
message("Temporary files saved to: ", temp_output_dir)
message("======================================")
