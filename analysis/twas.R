# Rscript analysis/twas.R SPrediXcan_results output.tsv [GRCg6a_Ensembl107_genes.tsv]
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:3, !file.exists(args[2]))
pattern <- "^ChickenGTEx_V1_(.+)_mRNA_ElasticNet_model_filtered_signif[.]csv$"
files <- list.files(args[1], pattern, full.names=TRUE)
stopifnot(length(files)>0)
out <- do.call(rbind, lapply(files, function(f) {
  x <- read.csv(f, stringsAsFactors=FALSE)
  stopifnot(all(c("gene","pvalue") %in% names(x)))
  x <- x[is.finite(x$pvalue), , drop=FALSE]
  stopifnot(all(x$pvalue >= 0 & x$pvalue <= 1), !anyDuplicated(x$gene))
  x$tissue <- sub(pattern, "\\1", basename(f))
  x$fdr <- p.adjust(x$pvalue, method="BH")
  x
}))
if (length(args)==3) {
  genes <- read.delim(args[3],colClasses="character")
  names(genes) <- sub("^gene_(start|end)$","\\1",names(genes))
  stopifnot(all(c("gene","chr","start","end") %in% names(genes)), !anyDuplicated(genes$gene))
  out <- merge(out,genes,by="gene",all.x=TRUE,sort=FALSE)
  out$candidate <- with(out, !is.na(chr) & sub("^chr","",chr)=="1" &
    as.numeric(start)<=36647366 & as.numeric(end)>=34647366 & fdr<0.05)
}
write.table(out,args[2],sep="\t",quote=FALSE,row.names=FALSE)
