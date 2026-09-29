#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(HiTC)
  library(rtracklayer)
  library(GenomicRanges)
})


# ==========================
# ==========================
iced_dir <- "data/patient-3d-genome-landscape/matrix/cancer/iced/100000"
raw_dir  <- "data/patient-3d-genome-landscape/matrix/cancer/raw/100000"
out_root <- "results/patient-3d-genome-landscape/2.compartment"

gene_anno_file <- "reference/gtf.bed"
resolution_label <- "100kb"
npc <- 1
expected_method <- "mean"
keep_chr <- paste0("chr", c(1:22, "X"))

message("[INFO] Loading gene annotation: ", gene_anno_file)

gene_anno <- read.delim(
  gene_anno_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

gene_anno <- gene_anno[gene_anno$type == "gene", ]

genes_gr <- GRanges(
  seqnames = gene_anno$seqnames,
  ranges = IRanges(
    start = gene_anno$start,
    end = gene_anno$end
  ),
  strand = gene_anno$strand,
  gene_id = gene_anno$gene_id,
  gene_name = gene_anno$gene_name,
  gene_type = gene_anno$gene_type
)

genes_gr <- genes_gr[as.character(seqnames(genes_gr)) %in% keep_chr]

message("[INFO] Genes used for gene density correction: ", length(genes_gr))

matrix_files <- list.files(
  iced_dir,
  pattern = "_100000_iced\\.matrix$",
  full.names = TRUE
)

if (length(matrix_files) == 0) {
  stop("No *_100000_iced.matrix found in: ", iced_dir)
}

message("[INFO] Found ", length(matrix_files), " iced.matrix files.")

for (hic_matrix_path in matrix_files) {

  base <- basename(hic_matrix_path)
  sample <- sub("_100000_iced\\.matrix$", "", base)

  hic_bed_path <- file.path(raw_dir, paste0(sample, "_100000_abs.bed"))

  if (!file.exists(hic_bed_path)) {
    warning("[SKIP] BED not found for ", sample, ": ", hic_bed_path)
    next
  }

  output_directory <- file.path(out_root, sample)
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

  output_file <- file.path(output_directory, paste0(sample, "_hg19_PC1_", resolution_label, ".bedgraph"))
  qc_file     <- file.path(output_directory, paste0(sample, "_PC1_QC_", resolution_label, ".tsv"))

  message("\n==============================")
  message("[SAMPLE] ", sample)
  message("[MATRIX] ", hic_matrix_path)
  message("[BED]    ", hic_bed_path)
  message("[OUT]    ", output_file)

  bins <- rtracklayer::import(hic_bed_path)
  bins <- bins[as.character(seqnames(bins)) %in% keep_chr]

  if (length(bins) == 0) {
    warning("[SKIP] No bins left after chromosome filtering for ", sample)
    next
  }

  chr_levels <- intersect(keep_chr, unique(as.character(seqnames(bins))))

  hiC <- tryCatch(
    importC(hic_matrix_path, xgi.bed = hic_bed_path),
    error = function(e) {
      warning("[SKIP] importC failed for ", sample, ": ", conditionMessage(e))
      NULL
    }
  )

  if (is.null(hiC)) next

  all_data <- list()
  qc_rows <- list()

  for (chr_name in chr_levels) {

    key <- paste0(chr_name, chr_name)

    if (!key %in% names(hiC)) {
      warning("[", sample, "] Skip ", chr_name, ": key not found: ", key)
      next
    }

    result_chr <- tryCatch({

      hiC_chr <- hiC[[key]]

      n_raw <- length(x_intervals(hiC_chr))
      message("[", sample, "] ", chr_name, " bins = ", n_raw)

      if (n_raw == 0) {
        warning("[", sample, "] Skip ", chr_name, ": empty intervals")
        return(NULL)
      }

      mat <- intdata(hiC_chr)

      if (all(is.na(mat)) || sum(mat, na.rm = TRUE) == 0) {
        warning("[", sample, "] Skip ", chr_name, ": empty matrix")
        return(NULL)
      }

      pc <- pca.hic(
        hiC_chr,
        normPerExpected = TRUE,
        method = expected_method,
        npc = npc
      )

      pc1_gr <- pc$PC1

      if (is.null(pc1_gr) || length(pc1_gr) == 0) {
        warning("[", sample, "] Skip ", chr_name, ": PC1 empty")
        return(NULL)
      }

      df_chr <- data.frame(
        chr = as.character(seqnames(pc1_gr)),
        start = as.integer(start(pc1_gr) - 1),
        end = as.integer(end(pc1_gr)),
        score = pc1_gr$score,
        stringsAsFactors = FALSE
      )

      df_chr <- df_chr[!is.na(df_chr$score), ]

      n_keep_before_gene_density <- nrow(df_chr)

      if (n_keep_before_gene_density == 0) {
        warning("[", sample, "] Skip ", chr_name, ": All PC1 scores are NA")
        return(NULL)
      }

      # ==========================
      # gene density 
      # ==========================
      pc1_bins_gr <- GRanges(
        seqnames = df_chr$chr,
        ranges = IRanges(
          start = df_chr$start + 1,
          end = df_chr$end
        )
      )

      genes_chr <- genes_gr[as.character(seqnames(genes_gr)) == chr_name]

      gene_counts <- countOverlaps(pc1_bins_gr, genes_chr)

      df_chr$gene_density <- gene_counts

      if (length(unique(df_chr$gene_density)) > 1 &&
          length(unique(df_chr$score)) > 1) {

        cor_gene_pc1 <- suppressWarnings(
          cor(
            df_chr$score,
            df_chr$gene_density,
            method = "spearman",
            use = "complete.obs"
          )
        )

        if (!is.na(cor_gene_pc1) && cor_gene_pc1 < 0) {
          df_chr$score <- -df_chr$score
          pc1_flipped <- TRUE
        } else {
          pc1_flipped <- FALSE
        }

      } else {
        cor_gene_pc1 <- NA
        pc1_flipped <- NA
      }

      n_keep <- nrow(df_chr)

      qc_chr <- data.frame(
        sample = sample,
        chr = chr_name,
        n_bins_raw = n_raw,
        n_bins_PC1_nonNA = n_keep_before_gene_density,
        n_bins_final = n_keep,
        n_bins_removed_or_NA = n_raw - n_keep,
        frac_removed_or_NA = (n_raw - n_keep) / n_raw,
        cor_gene_density_PC1 = cor_gene_pc1,
        PC1_flipped_by_gene_density = pc1_flipped,
        stringsAsFactors = FALSE
      )

      list(data = df_chr, qc = qc_chr)

    }, error = function(e) {
      warning("[", sample, "] Error on ", chr_name, ": ", conditionMessage(e))
      NULL
    })

    if (!is.null(result_chr)) {
      all_data[[chr_name]] <- result_chr$data
      qc_rows[[chr_name]] <- result_chr$qc
    }
  }

  if (length(all_data) == 0) {
    warning("[SKIP] No valid chromosome PC1 for ", sample)
    next
  }

  combined_df <- do.call(rbind, all_data)

  combined_df_out <- combined_df[, c("chr", "start", "end", "score")]

  write.table(
    combined_df_out,
    file = output_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  if (length(qc_rows) > 0) {
    qc_df <- do.call(rbind, qc_rows)

    write.table(
      qc_df,
      file = qc_file,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      col.names = TRUE
    )
  }

  message("[DONE] ", sample)
}

message("\n[ALL DONE]")