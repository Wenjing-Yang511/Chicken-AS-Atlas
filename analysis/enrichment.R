# Rscript analysis/enrichment.R featureCounts.txt genes_R_tsv_dir protein_coding_genes.bed AS_significant.tsv.gz NEW_DIR
library(data.table)

setDTthreads(2)
set.seed(20261217)
B <- 1000L
args <- commandArgs(TRUE)
stopifnot(length(args)==5L)
out <- args[5]; stopifnot(dir.create(out))
quant <- args[1]
x <- fread(quant, skip="Geneid")
sample_names <- sub("\\.filtered\\.bam$", "", basename(names(x)[-(1:6)]))
stopifnot(!anyDuplicated(sample_names), !anyDuplicated(x$Geneid), all(x$Length>0))
rates <- as.matrix(x[, -(1:6)]) / x$Length
tpm <- sweep(rates, 2L, colSums(rates)/1e6, "/")
dimnames(tpm) <- list(x$Geneid, sample_names)
tested <- rbindlist(lapply(list.files(args[2],pattern="[.]tsv$",full.names=TRUE),fread))
setnames(tested,c("sample","gene"),c("sample_id","peak_id"))

g <- fread(args[3],header=FALSE,col.names=c("chr","start","end","gene"))
g[, ':='(chr=as.character(chr), start=pmax(1L,start+1L-100000L), end=end+100000L)]
setkey(g,chr,start,end)
epi <- fread(args[4],select=c("sample_id","variant_id_7b","Line6_count","Line7_count"))
setnames(epi,"variant_id_7b","variant_id")
epi <- epi[is.finite(Line6_count) & is.finite(Line7_count)]
epi[, sample_id:=sub("ShellGland_CD$","ShellGland_CB",sub("ShellGland_CC$","ShellGland_CA",sample_id))]
tested[, sample_id:=sub("ShellGland_CD$","ShellGland_CB",sub("ShellGland_CC$","ShellGland_CA",sample_id))]
stopifnot(!anyDuplicated(tested[,.(sample_id,peak_id)]))
colnames(tpm) <- sub("ShellGland_CD$","ShellGland_CB",sub("ShellGland_CC$","ShellGland_CA",colnames(tpm)))
epi[, c("assay","tissue","indi") := tstrsplit(sample_id,"_",fixed=TRUE)]
assays <- c("ATAC","DNaseSeq","CTCF","H3K27ac","H3K27me3","H3K4me1","H3K4me3","Open_chromatin")
epi <- epi[assay %chin% assays]
epi[, c("chr","pos") := tstrsplit(variant_id,"_",fixed=TRUE)]
epi[, ':='(start=as.integer(pos),end=as.integer(pos),
           direction=fifelse(Line6_count>Line7_count,"Line6","Line7"))]
epi[assay=="H3K27me3", direction:=fifelse(direction=="Line6","Line7","Line6")]
original <- fread(file.path(dirname(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])),"assays.tsv"))
original[tissue=="ShellGland",indi:=fifelse(indi=="CC","CA","CB")]
original[, rna := paste("RNASeq",tissue,indi,sep="_")]
samples <- unique(original$rna)
stopifnot(all(samples %chin% colnames(tpm)))
null <- matrix(0,B,length(assays),dimnames=list(NULL,assays))
parts <- vector("list",length(samples)); balance <- parts
for(i in seq_along(samples)) {
  sample <- samples[i]
  rows <- original[rna==sample & assay %chin% assays]
  if(!nrow(rows)) next
  tissue_id <- rows$tissue[1]; ind <- rows$indi[1]
  eligible <- tested[sample_id==sample & peak_id %chin% g$gene & is.finite(fdr),
                     .(gene=peak_id,is_case=fdr<=0.05,direction)]
  eligible[, tpm := tpm[match(gene,rownames(tpm)),sample]]
  skipped <- eligible[is_case & (is.na(tpm)|tpm<=0),.N]
  eligible <- eligible[is.finite(tpm) & tpm>0]
  case <- which(eligible$is_case); ctrl <- which(!eligible$is_case)
  stopifnot(length(case)>0, length(ctrl)>0,
            all(eligible$direction[case] %chin% c("Line6","Line7")))
  variants <- epi[tissue==tissue_id & indi==ind,.(chr,start,end,assay,direction)]
  has_atac <- any(variants$assay=="ATAC")
  has_dnase <- any(variants$assay=="DNaseSeq")
  variants <- rbind(variants,
                    variants[assay %chin% c("ATAC","DNaseSeq")][,assay:="Open_chromatin"])
  active <- c(rows$assay[rows$assay!="ATAC"],if("ATAC" %in% rows$assay && has_atac) "ATAC",
              if("ATAC" %in% rows$assay && has_dnase) "DNaseSeq",
              if("ATAC" %in% rows$assay) "Open_chromatin")
  if(!length(active)) next
  tally <- foverlaps(variants,g[gene %chin% eligible$gene],nomatch=NULL)[,.N,by=.(gene,assay,direction)]
  tall <- array(0,c(nrow(eligible),length(active),2L))
  tally <- tally[assay %chin% active]
  tall[cbind(match(tally$gene,eligible$gene),match(tally$assay,active),
             match(tally$direction,c("Line6","Line7")))] <- tally$N
  calculate <- function(ids, dirs) vapply(seq_along(active),function(j)
    sum(tall[cbind(ids,j,dirs)]),numeric(1))
  obs <- calculate(case,match(eligible$direction[case],c("Line6","Line7")))
  breaks <- unique(quantile(log2(eligible$tpm),seq(0,1,length.out=21),names=FALSE))
  bins <- if(length(breaks)<2L) rep(1L,nrow(eligible)) else
    as.integer(cut(log2(eligible$tpm),breaks,include.lowest=TRUE))
  replacement <- length(ctrl)<length(case)
  repeat {
    labels <- sort(unique(bins))
    need <- vapply(labels,function(k) sum(bins[case]==k),integer(1))
    have <- vapply(labels,function(k) sum(bins[ctrl]==k),integer(1))
    if(all(have>=need) || (replacement && all(have[need>0]>0))) break
    k <- which(have<need)[1]
    nb <- intersect(c(k-1L,k+1L),seq_along(labels))
    stopifnot(length(nb)>0)
    target <- nb[which.max(have[nb]-need[nb])]
    bins[bins==labels[k]] <- labels[target]
  }
  pools <- lapply(labels,function(k) ctrl[bins[ctrl]==k])
  sim <- matrix(0,B,length(active))
  sim_med <- numeric(B)
  for(b in seq_len(B)){
    ids <- unlist(Map(function(p,n) p[sample.int(length(p),n,replace=n>length(p))],pools,need),use.names=FALSE)
    stopifnot(length(ids)==length(case), replacement || !anyDuplicated(ids))
    sim[b,] <- calculate(ids,sample.int(2L,length(ids),replace=TRUE))
    sim_med[b] <- median(eligible$tpm[ids])
  }
  null[,active] <- null[,active,drop=FALSE]+sim
  parts[[i]] <- data.table(tissue=tissue_id, indi=ind, assay=active, observed=obs, expected=colMeans(sim))
  balance[[i]] <- data.table(sample_id=sample, case_n=length(case), pool_n=length(ctrl),
                            cases_missing_positive_TPM=skipped, replacement=replacement, strata=length(labels),
                            median_case_TPM=median(eligible$tpm[case]),
                            median_control_TPM=median(sim_med),
                            median_pool_TPM=median(eligible$tpm[ctrl]))
}
detail <- rbindlist(parts)
summary <- detail[,.(tissue_individual_pairs=.N,observed_total=sum(observed),
                      observed=mean(observed),expected=mean(expected)),by=assay]
summary[, exceedances := mapply(function(a,x) sum(null[,a]>=x),assay,observed_total)]
summary[, ':='(empirical_p=(exceedances+1)/(B+1),fold_enrichment=observed/expected)]
summary <- summary[match(c("Open_chromatin","H3K27ac","H3K4me3","H3K4me1","CTCF","H3K27me3"),assay)]
stopifnot(!anyNA(summary$assay))
summary[,empirical_fdr:=p.adjust(empirical_p,"BH")]
fwrite(summary,file.path(out,"direction_test_result.tsv"),sep="\t")
detail[tissue=="ShellGland",indi:=fifelse(indi=="CA","CC","CD")]
fwrite(detail,file.path(out,"sample_results.tsv"),sep="\t")
fwrite(rbindlist(balance),file.path(out,"matching.tsv"),sep="\t")
