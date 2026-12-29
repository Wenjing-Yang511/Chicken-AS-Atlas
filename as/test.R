# Rscript as/test.R RNA|chromatin input.tsv results.tsv
args <- commandArgs(TRUE)
stopifnot(length(args)==3, args[1] %in% c("RNA","chromatin"), !file.exists(args[3]))
target <- if (args[1]=="RNA") 0.05 else 0.10
d <- read.delim(args[2], colClasses=c(contig="character",refAllele="character",altAllele="character"))
stopifnot(all(d$refCount + d$altCount == d$totalCount))
d <- subset(d, refCount >= 3 & altCount >= 3 & pmin(refCount,altCount)/totalCount >= 0.1)
stopifnot(nrow(d)>0)
exact <- function(x,n) vapply(seq_along(n), function(i)
    binom.test(x[i],n[i],p=0.5,alternative="two.sided")$p.value, numeric(1))
d$p_value <- exact(d$refCount,d$totalCount)
grid <- seq(0,target,by=1e-5)
observed <- findInterval(grid,sort(d$p_value))
keep <- observed > 0
set.seed(123)
cutoffs <- replicate(1000, {
    x <- rbinom(nrow(d), d$totalCount, 0.5)
    null <- exact(x,d$totalCount)
    # Stop before the first grid point exceeding the target.
    fdr <- findInterval(grid[keep],sort(null))/observed[keep]
    valid <- which(cumsum(fdr > target)==0)
    if (length(valid)) grid[keep][max(valid)] else NA_real_
})
d$threshold <- if (all(is.na(cutoffs))) NA_real_ else mean(cutoffs,na.rm=TRUE)
d$significant <- d$p_value <= d$threshold
write.table(d,args[3],sep="\t",quote=FALSE,row.names=FALSE)
