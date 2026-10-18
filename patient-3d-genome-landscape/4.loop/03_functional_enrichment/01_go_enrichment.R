#!/usr/bin/env Rscript
# Rebuild the full-DEG GO BP cache used by the retained reference-style figure.
suppressPackageStartupMessages({library(clusterProfiler);library(org.Hs.eg.db)})
args <- commandArgs(trailingOnly=TRUE)
out <- normalizePath(if(length(args)) args[[1]] else "GO_enrichment_pathway_first_common_unique")
results <- list();audits <- list();mappings <- list()
for(cancer in c("BRCA","LAML","LUAD")) {
  symbols <- unique(readLines(file.path(out,"inputs",paste0(cancer,".txt"))))
  converted <- bitr(symbols,fromType="SYMBOL",toType="ENTREZID",OrgDb=org.Hs.eg.db)
  converted$Cancer <- cancer;mappings[[cancer]] <- converted
  entrez <- unique(converted$ENTREZID)
  # Retain all tests; Python applies the per-cancer reference P <= 0.1 threshold.
  ego <- enrichGO(gene=entrez,OrgDb=org.Hs.eg.db,ont="BP",keyType="ENTREZID",
                  pAdjustMethod="none",pvalueCutoff=1,qvalueCutoff=1,
                  minGSSize=10,maxGSSize=500,readable=TRUE)
  table <- as.data.frame(ego)
  table$BH_FDR_diagnostic <- p.adjust(table$pvalue,method="BH")
  table$passes_reference_P_cutoff <- table$pvalue<=0.1
  table$Cancer <- cancer;results[[cancer]] <- table
  saveRDS(ego,file.path(out,paste0(cancer,"_full_DEG_GO_BP.rds")))
  audits[[cancer]] <- data.frame(Cancer=cancer,input_symbols=length(symbols),
    mapped_symbols=length(unique(converted$SYMBOL)),mapped_entrez=length(entrez),
    unmatched_symbols=length(setdiff(symbols,converted$SYMBOL)),
    background_GO_BP_genes=length(ego@universe),tested_terms=nrow(table),
    pAdjustMethod="none",minGSSize=10,maxGSSize=500,
    reference_P_01_terms=sum(table$pvalue<=0.1,na.rm=TRUE))
  writeLines(setdiff(symbols,converted$SYMBOL),file.path(out,paste0(cancer,"_unmapped_symbols.txt")))
  cat(cancer,"complete DEG",length(symbols),"tested GO",nrow(table),"\n")
}
write.table(do.call(rbind,results),file.path(out,"per_cancer_GO_BP_all_tested.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,audits),file.path(out,"GO_enrichment_audit.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,mappings),file.path(out,"SYMBOL_ENTREZID_mapping.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"GO_enrichment_R_sessionInfo.txt"))
