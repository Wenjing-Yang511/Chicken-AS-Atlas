# Rscript /path/to/analysis/deseq2.R   (working directory contains counts.tsv.gz and samples.tsv)
suppressPackageStartupMessages(library(DESeq2))
stopifnot(packageVersion("DESeq2") == "1.46.0", !file.exists("summary.tsv"))
writeLines(capture.output(sessionInfo()),"session.txt")
raw=as.matrix(read.delim("counts.tsv.gz",row.names=1))
m=read.delim("samples.tsv",row.names=1)
stopifnot(identical(colnames(raw),rownames(m)),ncol(raw)==17,all(raw>=0))
m$Group=factor(m$Group,levels=c("Control","Tumorous","Survivor"))
stopifnot(all(table(m$Group)==c(5,7,5)))
m$Pooled=factor(ifelse(m$Group=="Control","Control","Challenged"))
genes=c(LYZ="ENSGALG00010011983",RAB3IP="ENSGALG00010012133")
raw=raw[rowSums(raw)>10,,drop=FALSE]
stopifnot(all(genes %in% rownames(raw)))
tab=function(x,f) write.table(x,f,sep="\t",quote=FALSE,row.names=FALSE)
fit=function(form)DESeqDataSetFromMatrix(raw,m,form)
dds=DESeq(fit(~Group))
expdata=data.frame(m[,1:5],Run=rownames(m),sizeFactor=sizeFactors(dds))
for(i in names(genes)){
 expdata[[paste0(i,"_raw")]]=raw[genes[i],]
 expdata[[paste0(i,"_norm")]]=counts(dds,normalized=TRUE)[genes[i],]
}
tab(expdata,"expression.tsv")
report=function(x,label,global=FALSE){
 df=as.data.frame(x)
 if(global)df[,c("log2FoldChange","lfcSE")]=NA_real_
 tab(data.frame(GeneID=rownames(df),df),paste0(label,".tsv"))
 print(c(label,nrow(df),sum(!is.na(df$padj))))
 data.frame(contrast=label,Gene=names(genes),ID=unname(genes),df[genes,],row.names=NULL)
}
a=report(results(dds,contrast=c("Group","Tumorous","Control")),"Tumorous_vs_Control")
b=report(results(dds,contrast=c("Group","Survivor","Control")),"Survivor_vs_Control")
c1=report(results(dds,contrast=c("Group","Survivor","Tumorous")),"Survivor_vs_Tumorous")
lrt=DESeq(fit(~Group),test="LRT",reduced=~1)
g=report(results(lrt),"Overall_LRT",TRUE)
pooled=DESeq(fit(~Pooled))
p=report(results(pooled,contrast=c("Pooled","Challenged","Control")),"Pooled_vs_Control")
ans=rbind(a,b,c1,g,p)
print(ans);tab(ans,"summary.tsv")
