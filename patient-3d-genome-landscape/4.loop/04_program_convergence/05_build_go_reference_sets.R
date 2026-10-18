#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(AnnotationDbi);library(org.Hs.eg.db);library(GO.db)})
args<-commandArgs(trailingOnly=TRUE);out<-args[1]
programs<-read.delim(file.path(out,'program_definitions.tsv'),check.names=FALSE)
map<-AnnotationDbi::select(org.Hs.eg.db,keys=programs$GO_ID,keytype='GOALL',columns=c('SYMBOL','ENTREZID','ONTOLOGYALL'))
map<-unique(map[!is.na(map$SYMBOL)&nzchar(map$SYMBOL)&map$ONTOLOGYALL=='BP',c('GOALL','ENTREZID','SYMBOL')])
colnames(map)<-c('GO_ID','ENTREZID','gene_name')
map<-map[order(map$GO_ID,map$gene_name,map$ENTREZID),]
write.table(map,file.path(out,'GO_reference_gene_mapping.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
audit<-list()
for(i in seq_len(nrow(programs))){
 p<-programs[i,];symbols<-sort(unique(map$gene_name[map$GO_ID==p$GO_ID]))
 stopifnot(length(symbols)>2)
 term<-AnnotationDbi::select(GO.db,keys=p$GO_ID,keytype='GOID',columns='TERM')$TERM[1]
 stopifnot(term==p$Description)
 writeLines(symbols,file.path(out,paste0(p$slug,'_reference_genes.txt')))
 audit[[i]]<-data.frame(GO_ID=p$GO_ID,Description=term,reference_gene_n=length(symbols),org_Hs_eg_db=as.character(packageVersion('org.Hs.eg.db')),GO_db=as.character(packageVersion('GO.db')),mapping='GOALL: term plus descendants; full annotated human symbol set, not DEG hits')
}
write.table(do.call(rbind,audit),file.path(out,'GO_reference_set_audit.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'GO_reference_R_sessionInfo.txt'))
