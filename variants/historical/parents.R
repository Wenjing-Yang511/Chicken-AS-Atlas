# Rscript variants/historical/parents.R genotypes.tsv informative.tsv
# Matched biallelic sites, genotypes coded as ALT dosage.
args <- commandArgs(TRUE)
stopifnot(length(args)==2,!file.exists(args[2]))
d <- read.delim(args[1],colClasses="character")
stopifnot(all(c("contig","position","ref","alt","Line6","Line7","CA","CB") %in% names(d)))
x <- subset(d,CA==1 & CB==1 & ((Line6==0 & Line7==2)|(Line6==2 & Line7==0)))
x$base6 <- with(x,ifelse(Line6==2,alt,ref))
x$base7 <- with(x,ifelse(Line7==2,alt,ref))
write.table(x,args[2],sep="\t",quote=FALSE,row.names=FALSE)
