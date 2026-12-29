# Rscript analysis/downsample.R HETEROGENEITY_OUTPUT NEW_DIR CORES [pairs.tsv]
library(data.table)
library(glmmTMB)
library(parallel)
setDTthreads(2)
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4)
out <- args[2]
cores <- as.integer(args[3])
stopifnot(cores>=1,dir.create(out))
source(file.path(dirname(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])), "models.R"))
read_table <- function(a,f) fread(file.path(args[1],paste0("assay_",a),"depth_10",f),logical01=FALSE)
rna <- read_table("RNASeq","eligible.tsv.gz")
ocr <- read_table("ATAC","eligible.tsv.gz")
set.seed(20261219)
if (length(args)==4L) {
 pairs <- fread(args[4])
} else {
metadata <- function(d) {
 setorder(d,test_id,tissue,individual)
 d[,.(signature=paste(tissue,individual,collapse="|"), depths=list(total_depth), n_tissues=uniqueN(tissue)),by=test_id]
}
a <- metadata(rna); b <- metadata(ocr)
print(a[, .(median_tissues=median(n_tissues),n=.N)])
print(b[, .(median_tissues=median(n_tissues),n=.N)])
# Randomly traverse OCR sites with exact tissue–individual signatures shared by RNA.
# Pick uniformly among unused RNA candidates whose depth meets the target in every cell.
groups <- split(seq_len(nrow(a)),a$signature)
ix <- which(b$signature %chin% names(groups))
used <- rep(FALSE,nrow(a))
res <- vector("list",1500L); n <- 0L
for(j in sample(ix)){
 cand <- groups[[b$signature[j]]]
 cand <- cand[!used[cand]]
 if(!length(cand)) next
 target <- b$depths[[j]]
 k <- NA_integer_
 for(i in cand[sample.int(length(cand))]){
   if(all(a$depths[[i]]>=target)){k<-i;break}
 }
 if(is.na(k)) next
 used[k] <- TRUE
 n <- n+1L
 res[[n]] <- data.table(pair=n,rna=a$test_id[k],ocr=b$test_id[j],n_tissues=b$n_tissues[j])
 if(n==length(res)) break
}
pairs <- rbindlist(res)
}
stopifnot(nrow(pairs)==1500L, !anyDuplicated(pairs$rna), !anyDuplicated(pairs$ocr),
          all(pairs$rna %in% rna$test_id),all(pairs$ocr %in% ocr$test_id))
fwrite(pairs,file.path(out,"pairs.tsv"),sep="\t")
x <- merge(rna,pairs[,.(pair,test_id=rna)],by="test_id")
y <- merge(ocr,pairs[,.(pair,test_id=ocr)],by="test_id")
nx <- nrow(x)
x <- merge(x,y[,.(pair,tissue,individual,target=total_depth)],by=c("pair","tissue","individual"))
stopifnot(nrow(x)==nx,nrow(x)==nrow(y),all(x$total_depth>=x$target))
fwrite(x[,.(pair,tissue,individual,rna_depth=total_depth,ocr_depth=target)],file.path(out,"depths.tsv"),sep="\t")
pre <- read_table("RNASeq","global_SNV_heterogeneity.tsv.gz")
control <- read_table("ATAC","global_SNV_heterogeneity.tsv.gz")
matched <- copy(x)
for(seed in 20261219:20261223) {
x <- copy(matched)
set.seed(seed)
x[, alt_count := as.integer(rhyper(.N,alt_count,ref_count,target))]
x[, ':='(ref_count=target-alt_count,total_depth=target)]
stopifnot(all(x$alt_count>=0L & x$ref_count>=0L))
disp <- x[, .(n=.N),by=observation_group]$observation_group
disp <- sample(disp,min(length(disp),10000L))
fit <- glmmTMB(cbind(alt_count,ref_count)~individual+(1|observation_group),
               data=x[observation_group %chin% disp],family=betabinomial())
log_phi <- unname(fixef(fit)$disp[[1]])
rho <- 1/(1+exp(log_phi))
stopifnot(is.finite(rho),rho<1e-6 || (fit$fit$convergence==0 && fit$sdr$pdHess))
MODEL_FAMILY <- if(rho<1e-6) "binomial" else "betabinomial"
dat <- x
setkey(dat,test_id)
cat("start LRT",seed,nrow(pairs),rho,"\n");flush.console()
post <- rbindlist(mclapply(pairs$rna,fit_global_lrt,mc.cores=cores),fill=TRUE)
fwrite(post,file.path(out,sprintf("down_%d.tsv",seed)),sep="\t")
extract <- function(d,id) {
 i <- match(id,d$test_id)
 ifelse(d$status[i]=="ok",d$p_value[i],NA_real_)
}
vals <- data.table(raw=extract(pre,pairs$rna),down=extract(post,pairs$rna),ocr=extract(control,pairs$ocr))
ok <- complete.cases(vals)
stopifnot(all(ok))
r <- vals[ok,lapply(.SD,function(v) sum(p.adjust(v,"BH")<.05))]
ans <- data.table(seed=seed,matched=nrow(pairs),successful=sum(ok),rho=rho,
                  rna_before_n=r$raw,rna_after_n=r$down,ocr_n=r$ocr)
fwrite(ans,file.path(out,sprintf("summary_%d.tsv",seed)),sep="\t")
print(ans)

}
