#!/usr/bin/env Rscript
# Run GO Biological Process enrichment for HiNT CN-neutral gene sets.

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(GOSemSim)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) {
  normalizePath(args[[1]])
} else {
  normalizePath(
    "results/patient-3d-genome-landscape/4.loop/HiNT_CNV",
    mustWork = FALSE
  )
}
resolution <- if (length(args) >= 2) as.integer(args[[2]]) else 100000L

output_dir <- file.path(
  root,
  "analysis",
  "cross_cancer",
  paste0("res_", resolution / 1000, "kb"),
  "HiNT_official_0.3",
  "redrawn_exact_original_style"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cancers <- c("NSCLC", "BRCA", "LAML")
neutral <- lapply(cancers, function(cancer) {
  path <- file.path(
    root,
    "03_CN_neutral_loops",
    cancer,
    paste0("res_", resolution / 1000, "kb"),
    paste0(cancer, "_CN_neutral_loop_DEG.txt")
  )
  unique(trimws(readLines(path)))
})
names(neutral) <- cancers

gene_sets <- list(
  Common = Reduce(intersect, neutral),
  BRCA_specific = setdiff(neutral$BRCA, union(neutral$NSCLC, neutral$LAML)),
  LAML_specific = setdiff(neutral$LAML, union(neutral$NSCLC, neutral$BRCA)),
  NSCLC_specific = setdiff(neutral$NSCLC, union(neutral$BRCA, neutral$LAML))
)

results <- list()
audit <- data.frame()
for (group in names(gene_sets)) {
  symbols <- unique(gene_sets[[group]])
  writeLines(symbols, file.path(output_dir, paste0(group, "_CN_neutral_genes.txt")))
  converted <- bitr(
    symbols,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  entrez <- unique(converted$ENTREZID)
  enriched <- data.frame()
  if (length(entrez) > 0) {
    ego <- enrichGO(
      gene = entrez,
      OrgDb = org.Hs.eg.db,
      ont = "BP",
      pAdjustMethod = "none",
      pvalueCutoff = 0.1,
      qvalueCutoff = 1,
      readable = TRUE
    )
    if (nrow(as.data.frame(ego)) > 0) {
      ego <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
      enriched <- as.data.frame(ego)
      enriched$Group <- group
      results[[group]] <- enriched
    }
  }
  audit <- rbind(
    audit,
    data.frame(
      Group = group,
      input_gene_n = length(symbols),
      mapped_entrez_n = length(entrez),
      enriched_term_n = nrow(enriched)
    )
  )
}

write.csv(
  audit,
  file.path(output_dir, "CN_neutral_GO_enrichment_audit.csv"),
  row.names = FALSE
)
go <- if (length(results)) bind_rows(results) else data.frame()
write.csv(
  go,
  file.path(output_dir, "CN_neutral_GO_BP_simplified.csv"),
  row.names = FALSE
)
