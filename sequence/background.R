# Rscript sequence/background.R positives.bed NEW_DIR
library(gkmSVM)
library(BSgenome.Ggallus.GRCg7b.masked)
args <- commandArgs(TRUE)
stopifnot(length(args)==2,dir.create(args[2]))
genNullSeqs(inputBedFN=args[1],nMaxTrials=10,xfold=1,
    genome=BSgenome.Ggallus.GRCg7b.masked,
    outputPosFastaFN=file.path(args[2],"positive.fa"),
    outputBedFN=file.path(args[2],"negative.bed"),
    outputNegFastaFN=file.path(args[2],"negative.fa"))
