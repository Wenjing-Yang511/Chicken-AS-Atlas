# Rscript as/sites.R AS_all_tested.tsv.gz RNASeq_Adipose_CA
# Input: Zenodo v2 (10.5281/zenodo.25892862), all tested sites, not the significant subset.
# Output for fragments.cpp: chromosome, 1-based position, Line 6 and Line 7
# bases, corresponding read counts, gene ID (tab-separated, no header).
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, grepl("^RNASeq_[A-Za-z0-9_]+$", args[2]))
sample_id <- args[2]
out <- paste0(sample_id, ".sites")
stopifnot(!file.exists(out))

read_sample <- function(path, id) {
    con <- gzfile(path, "rt")
    on.exit(close(con))
    header <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1]]
    cols <- c("chr_7b", "pos_7b", "Line6_allele", "Line7_allele",
              "Line6_count", "Line7_count", "feature_id")
    stopifnot(header[1] == "sample_id", all(c(cols, "parent_status") %in% header))
    chunks <- list()
    repeat {
        lines <- readLines(con, n = 50000L)
        if (!length(lines)) break
        rows <- lines[startsWith(lines, paste0(id, "\t"))]
        if (!length(rows)) next
        d <- read.delim(text = rows, header = FALSE, col.names = header,
                        colClasses = "character", quote = "", fill = FALSE)
        chunks[[length(chunks) + 1L]] <- d[d$parent_status %in% "matched", cols]
    }
    if (!length(chunks)) stop("Sample not found in the tested atlas: ", id)
    unique(do.call(rbind, chunks))
}

s <- read_sample(args[1], sample_id)
stopifnot(nrow(s) > 0L, !anyNA(s), all(grepl("^ENSGALG[0-9]+$", s$feature_id)),
          all(grepl("^[1-9][0-9]*$", s$pos_7b)), all(grepl("^[ACGT]$", s$Line6_allele)),
          all(grepl("^[ACGT]$", s$Line7_allele)), all(s$Line6_allele != s$Line7_allele),
          all(grepl("^[0-9]+$", s$Line6_count)), all(grepl("^[0-9]+$", s$Line7_count)))
sites <- unique(s[1:6])
stopifnot(!anyDuplicated(sites[1:2]))
write.table(s, out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
message(nrow(sites), " sites, ", length(unique(s$feature_id)), " genes, ",
        nrow(s), " site-gene pairs")
