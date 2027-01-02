# Rscript as/test.R RNA|chromatin input.tsv results.tsv
# For RNA, use the full per-sample count table before exon and parental-site selection.
args <- commandArgs(TRUE)
stopifnot(length(args)==3, args[1] %in% c("RNA","chromatin"), !file.exists(args[3]))
target <- if (args[1]=="RNA") 0.05 else 0.10
d <- read.delim(args[2], colClasses=c(contig="character",refAllele="character",altAllele="character"))
stopifnot(all(d$refCount + d$altCount == d$totalCount))
d <- subset(d, refCount >= 3 & altCount >= 3 & pmin(refCount,altCount)/totalCount >= 0.1)
stopifnot(nrow(d)>0)
exact <- function(x,n) vapply(seq_along(n), function(i)
    binom.test(x[i],n[i],p=0.5,alternative="two.sided")$p.value, numeric(1))
if (args[1] == "RNA") {
    exact <- function(x,n) pmin(1,2*pbinom(pmin(x,n-x),n,0.5))
    check <- unique(round(seq(1,nrow(d),length.out=150)))
    reference <- vapply(check,function(i) binom.test(d$refCount[i],d$totalCount[i],p=0.5)$p.value,numeric(1))
    stopifnot(max(abs(reference-exact(d$refCount[check],d$totalCount[check]))) < 1e-9)
}
d$p_value <- exact(d$refCount,d$totalCount)
grid <- seq(0,target,by=1e-5)
observed <- findInterval(grid,sort(d$p_value))
keep <- observed > 0
grid <- grid[keep]
observed <- observed[keep]
set.seed(123)
cutoffs <- replicate(1000, {
    x <- rbinom(nrow(d), d$totalCount, 0.5)
    null <- exact(x,d$totalCount)
    fdr <- findInterval(grid,sort(null[null <= target]))/observed
    valid <- which(cumsum(fdr > target)==0)
    if (length(valid)) grid[max(valid)] else NA_real_
})
d$threshold <- if (all(is.na(cutoffs))) NA_real_ else mean(cutoffs,na.rm=TRUE)
d$significant <- !is.na(d$threshold) & d$p_value <= d$threshold
write.table(d,args[3],sep="\t",quote=FALSE,row.names=FALSE)

