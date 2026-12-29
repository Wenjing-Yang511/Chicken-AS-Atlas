# Rscript as/genes.R SAMPLE.genes results.tsv
args <- commandArgs(TRUE)
stopifnot(length(args)==2,!file.exists(args[2]))
d <- read.table(args[1],colClasses=c("character","character",rep("numeric",6)),col.names=c("sample","gene","fragments","multi","conflict","n6","n7","extra"))
stopifnot(length(unique(d$sample))==1,!anyDuplicated(d$gene),all(d$n6+d$n7+d$conflict==d$fragments))
d$p <- with(d,pmin(1,2*pbinom(pmin(n6,n7),n6+n7,0.5)))
d$fdr <- p.adjust(d$p,"BH")
d$ASE <- d$fdr <= 0.05
d$direction <- with(d,ifelse(n6>n7,"Line6",ifelse(n7>n6,"Line7",NA)))
write.table(d,args[2],sep="\t",quote=FALSE,row.names=FALSE)
