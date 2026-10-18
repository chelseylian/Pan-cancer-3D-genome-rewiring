#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(clusterProfiler);library(GOSemSim);library(org.Hs.eg.db)})
args <- commandArgs(trailingOnly=TRUE)
out <- normalizePath(args[[1]])
raw <- read.delim(file.path(out,"GO_common_unique_before_simplify.tsv"),check.names=FALSE)
groups <- c("Common","BRCA_unique","LAML_unique","LUAD_unique")
sem <- godata("org.Hs.eg.db",ont="BP",computeIC=FALSE)
reduce <- getFromNamespace("simplify_internal","clusterProfiler")
results <- list();statuses <- list();audit <- list()
for(group in groups) {
  original <- raw[raw$Group==group,,drop=FALSE]
  slim <- if(nrow(original)) reduce(res=original,cutoff=.7,by="p.adjust",select_fun=min,
                                    measure="Wang",ontology="BP",semData=sem) else original
  results[[group]] <- slim
  statuses[[group]] <- data.frame(Group=rep(group,nrow(original)),ID=original$ID,
    Description=original$Description,pvalue=original$pvalue,retained=original$ID %in% slim$ID)
  audit[[group]] <- data.frame(Group=group,before_terms=nrow(original),after_terms=nrow(slim),
                               removed_terms=nrow(original)-nrow(slim),Wang_cutoff=.7)
  write.table(slim,file.path(out,paste0(group,"_GO_simplified.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
  cat(group,"before",nrow(original),"after",nrow(slim),"\n")
}
write.table(do.call(rbind,results),file.path(out,"GO_common_unique_simplified.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,statuses),file.path(out,"GO_simplify_status.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,audit),file.path(out,"GO_simplify_audit.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"R_sessionInfo.txt"))
