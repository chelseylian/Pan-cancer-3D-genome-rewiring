#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
  library(biomaRt)
})

# Shared expression matrix and cancer-type root directory
EXPR_FILE <- "data/tcga_gtex/TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2"
TCGA_ROOT <- "output/tcga_gtex"

# Automatically process every cancer directory containing both sample lists.
CANCER_TYPES <- list.dirs(TCGA_ROOT, full.names = FALSE, recursive = FALSE)
CANCER_TYPES <- CANCER_TYPES[vapply(CANCER_TYPES, function(x) {
  file.exists(file.path(TCGA_ROOT, x, "cancer_sample_client.csv")) &&
    file.exists(file.path(TCGA_ROOT, x, "normal_sample_client.csv"))
}, logical(1))]
if (!length(CANCER_TYPES)) stop("No eligible cancer-type directories were found.")

# Analysis parameters
padj_cutoff <- 0.05
log2fc_cutoff <- 0.585  # log2(1.5)
min_log2_expr <- 1
min_samples <- 3

# Read the shared expression matrix once.
expr <- read.table(EXPR_FILE, header=TRUE, sep="\t", quote="", comment.char="",
                   check.names=FALSE, row.names=1)
expr <- as.matrix(expr)
mode(expr) <- "numeric"

for (cancer_type in CANCER_TYPES) {
  cat("\n[INFO] Processing:", cancer_type, "\n")
  cancer_dir <- file.path(TCGA_ROOT, cancer_type)
  tumor_df <- read.csv(file.path(cancer_dir, "cancer_sample_client.csv"), stringsAsFactors=FALSE)
  normal_df <- read.csv(file.path(cancer_dir, "normal_sample_client.csv"), stringsAsFactors=FALSE)
  if (!"sample" %in% names(tumor_df) || !"sample" %in% names(normal_df))
    stop("Both sample-list files must contain a 'sample' column.")

  tumor <- unique(tumor_df$sample)
  normal <- unique(normal_df$sample)
  overlap <- intersect(tumor, normal)
  if (length(overlap)) stop("Samples occur in both tumor and normal lists: ", paste(overlap, collapse=", "))
  tumor_found <- intersect(tumor, colnames(expr))
  normal_found <- intersect(normal, colnames(expr))
  outdir <- file.path(cancer_dir, "limma_result")
  dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
  if (length(tumor_found)<2 || length(normal_found)<2)
    stop("Too few matched samples for ", cancer_type)

  selected <- c(tumor_found, normal_found)
  expr_sub <- expr[, selected, drop=FALSE]
  group_info <- data.frame(
    sample=selected,
    group=c(rep("Tumor", length(tumor_found)), rep("Normal", length(normal_found)))
  )
  write.csv(group_info, file.path(outdir, "t_and_n_limma.csv"), row.names=FALSE, quote=FALSE)
  write.csv(data.frame(gene_id=rownames(expr_sub), expr_sub, check.names=FALSE),
            file.path(outdir, paste0(cancer_type, "_tumor_normal_log2_matrix.csv")),
            row.names=FALSE, quote=FALSE)

  keep <- rowSums(expr_sub > min_log2_expr) >= min_samples
  expr_filt <- expr_sub[keep, , drop=FALSE]
  group <- factor(group_info$group, levels=c("Normal", "Tumor"))
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)
  fit <- lmFit(expr_filt, design)
  contrast_matrix <- makeContrasts(Tumor_vs_Normal=Tumor-Normal, levels=design)
  fit2 <- eBayes(contrasts.fit(fit, contrast_matrix))
  res <- topTable(fit2, coef="Tumor_vs_Normal", number=Inf, sort.by="P")
  res$gene_id <- rownames(res)
  names(res)[names(res)=="adj.P.Val"] <- "padj"
  names(res)[names(res)=="P.Value"] <- "pvalue"
  names(res)[names(res)=="logFC"] <- "log2FoldChange"

  ids <- gsub("\\..*", "", res$gene_id)
  mart <- useMart("ensembl", dataset="hsapiens_gene_ensembl", host="mart.ensembl.org")
  ann <- getBM(attributes=c("ensembl_gene_id", "external_gene_name"),
               filters="ensembl_gene_id", values=unique(ids), mart=mart)
  ann <- ann[!duplicated(ann$ensembl_gene_id), ]
  res$gene_ids_no_version <- ids
  res <- merge(res, ann, by.x="gene_ids_no_version", by.y="ensembl_gene_id", all.x=TRUE, sort=FALSE)
  missing_name <- is.na(res$external_gene_name) | res$external_gene_name==""
  res$external_gene_name[missing_name] <- res$gene_ids_no_version[missing_name]
  final <- res[, c("external_gene_name", "log2FoldChange", "pvalue", "padj")]
  final <- final[complete.cases(final), ]
  final <- final[order(final$padj, -final$log2FoldChange), ]
  sig <- subset(final, padj < padj_cutoff & abs(log2FoldChange) > log2fc_cutoff)
  write.csv(final, file.path(outdir, paste0(cancer_type, "_limma_deg_all_annotated.csv")), row.names=FALSE)
  write.csv(sig, file.path(outdir, paste0(cancer_type, "_limma_deg_filtered_annotated.csv")), row.names=FALSE)
  cat("[INFO]", cancer_type, "completed:", nrow(sig), "significant genes\n")
}
