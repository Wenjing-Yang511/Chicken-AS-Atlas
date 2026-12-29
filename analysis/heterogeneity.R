# Rscript analysis/heterogeneity.R RNASeq|ATAC|MARK 10 AS_all_tested.tsv.gz OUTPUT_DIR CORES


suppressPackageStartupMessages({
  library(data.table)
  library(glmmTMB)
  library(emmeans)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L) {
  stop(
    "Usage: Rscript heterogeneity.R ",
    "ASSAY DEPTH INPUT_FILE OUTPUT_ROOT N_CORES"
  )
}

TARGET_ASSAY <- args[[1L]]
MIN_TOTAL_DEPTH <- as.integer(args[[2L]])
INPUT_FILE <- args[[3L]]
OUTPUT_ROOT <- args[[4L]]
N_CORES <- as.integer(args[[5L]])

if (!is.finite(MIN_TOTAL_DEPTH) || MIN_TOTAL_DEPTH < 1L) {
  stop("DEPTH must be a positive integer.")
}
if (!is.finite(N_CORES) || N_CORES < 1L) {
  stop("N_CORES must be a positive integer.")
}


MIN_TISSUES <- 2L
GLOBAL_FDR_CUTOFF <- 0.05
TISSUE_ALPHA <- 0.05

REQUIRE_TWO_INDIVIDUALS_PER_TISSUE <- TRUE

EXCLUDE_TISSUES <- c("ShellGland")

DISPERSION_MAX_GROUPS <- 10000L
DISPERSION_MIN_GROUPS <- 100L
RHO_BINOMIAL_BOUNDARY <- 1e-6

GLOBAL_CHUNK_SIZE <- 500L
TISSUE_CHUNK_SIZE <- 200L

SEED <- 20260817L + MIN_TOTAL_DEPTH

JOB_DIR <- file.path(
  OUTPUT_ROOT,
  paste0("assay_", TARGET_ASSAY),
  paste0("depth_", MIN_TOTAL_DEPTH)
)
stopifnot(!dir.exists(JOB_DIR), dir.create(JOB_DIR, recursive=TRUE))

log_message <- function(...) {
  cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), ..., "\n")
  flush.console()
}


log_message("Loading", INPUT_FILE)
if (grepl("[.]tsv([.]gz)?$", INPUT_FILE)) {
  dat <- fread(INPUT_FILE,colClasses=list(character=c("ref_7b","alt_7b")),select=c("variant_id_7b","ref_7b","alt_7b","ref_count","alt_count","sample_id"))
  setnames(dat,c("variant_id_7b","ref_7b","alt_7b"),c("variant_id","ref","alt"))
} else {
input_env <- new.env(parent = emptyenv())
loaded_names <- load(INPUT_FILE, envir = input_env)

if ("AS_all_tested" %in% loaded_names) {
  dat <- as.data.table(get("AS_all_tested", envir = input_env))
} else if (length(loaded_names) == 1L) {
  dat <- as.data.table(get(loaded_names[[1L]], envir = input_env))
} else {
  stop("Could not identify AS_all_tested in INPUT_FILE.")
}

rm(input_env)
}
required_columns <- c(
  "variant_id", "ref", "alt", "ref_count", "alt_count", "sample_id"
)
missing_columns <- setdiff(required_columns, names(dat))
if (length(missing_columns) > 0L) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}

target_prefixes <- if (TARGET_ASSAY == "ATAC") {
  c("ATAC_", "DNaseSeq_")
} else {
  paste0(TARGET_ASSAY, "_")
}
keep_rows <- Reduce(
  `|`,
  lapply(target_prefixes, function(prefix) startsWith(dat$sample_id, prefix))
)
dat <- dat[keep_rows, ..required_columns]
rm(keep_rows)
invisible(gc())

if (nrow(dat) == 0L) {
  stop("No rows found for assay: ", TARGET_ASSAY)
}

sample_parts <- tstrsplit(dat$sample_id, "_", fixed = TRUE)
if (length(sample_parts) != 3L) {
  stop(
    "sample_id must have exactly three underscore-separated fields: ",
    "assay_tissue_individual."
  )
}

dat[, `:=`(
  original_assay = sample_parts[[1L]],
  tissue = sample_parts[[2L]],
  individual = sample_parts[[3L]]
)]

dat[, assay := fcase(
  original_assay %chin% c("ATAC", "DNaseSeq"), "ATAC",
  default = original_assay
)]

dat <- dat[assay == TARGET_ASSAY]

if (length(EXCLUDE_TISSUES) > 0L) {
  dat <- dat[!tissue %chin% EXCLUDE_TISSUES]
}

dat[, `:=`(
  ref_count = as.integer(ref_count),
  alt_count = as.integer(alt_count),
  total_depth = as.integer(ref_count + alt_count)
)]

dat <- dat[
  !is.na(ref_count) & !is.na(alt_count) &
    ref_count >= 0L & alt_count >= 0L &
    total_depth >= MIN_TOTAL_DEPTH
]


merged_unit_columns <- c(
  "variant_id", "ref", "alt", "assay", "tissue", "individual"
)
technical_unit_columns <- c(merged_unit_columns, "original_assay")

count_conflicts <- dat[, .(
  n_count_pairs = uniqueN(paste(ref_count, alt_count, sep = ":"))
), by = technical_unit_columns][n_count_pairs > 1L]

if (nrow(count_conflicts) > 0L) {
  fwrite(
    count_conflicts,
    file.path(JOB_DIR, "conflicting_counts.tsv.gz"),
    sep = "\t"
  )
  stop("Conflicting counts exist within an original assay; inspect output.")
}

dat <- unique(
  dat[, .(
    variant_id, ref, alt, assay, tissue, individual, original_assay,
    ref_count, alt_count, total_depth
  )],
  by = technical_unit_columns
)

if (TARGET_ASSAY == "ATAC") {
  dat[, technology_priority := fifelse(original_assay == "ATAC", 1L, 2L)]
  setorderv(dat, c(merged_unit_columns, "technology_priority"))
  dat <- dat[, .SD[1L], by = merged_unit_columns]
  dat[, technology_priority := NULL]
}

dat[, test_id := paste(variant_id, ref, alt, assay, sep = "|")]
dat[, observation_group := paste(test_id, tissue, sep = "||")]

technology_flags <- dat[, .(
  n_original_assays = uniqueN(original_assay),
  original_assays = paste(sort(unique(original_assay)), collapse = "+"),
  mixed_OCR_technology = uniqueN(original_assay) > 1L
), by = test_id]


cell_structure <- dat[, .(
  n_individuals_in_tissue = uniqueN(individual),
  n_observations_in_tissue = .N,
  min_depth_in_tissue = min(total_depth)
), by = .(test_id, tissue)]

if (REQUIRE_TWO_INDIVIDUALS_PER_TISSUE) {
  paired_cells <- cell_structure[
    n_individuals_in_tissue >= 2L,
    .(test_id, tissue)
  ]
  dat <- dat[
    paired_cells,
    on = .(test_id, tissue),
    nomatch = 0L
  ]

  cell_structure <- dat[, .(
    n_individuals_in_tissue = uniqueN(individual),
    n_observations_in_tissue = .N,
    min_depth_in_tissue = min(total_depth)
  ), by = .(test_id, tissue)]
}

technology_flags <- dat[, .(
  n_original_assays = uniqueN(original_assay),
  original_assays = paste(sort(unique(original_assay)), collapse = "+"),
  mixed_OCR_technology = uniqueN(original_assay) > 1L
), by = test_id]

eligibility <- cell_structure[, .(
  n_tissues = uniqueN(tissue),
  all_tissues_have_two_individuals = all(n_individuals_in_tissue >= 2L),
  min_depth = min(min_depth_in_tissue),
  n_observations = sum(n_observations_in_tissue)
), by = test_id]

eligibility <- merge(
  eligibility,
  unique(dat[, .(test_id, variant_id, ref, alt, assay)]),
  by = "test_id",
  all.x = TRUE
)
eligibility <- merge(
  eligibility,
  technology_flags,
  by = "test_id",
  all.x = TRUE
)

eligibility[, eligible :=
  n_tissues >= MIN_TISSUES &
  (!REQUIRE_TWO_INDIVIDUALS_PER_TISSUE | all_tissues_have_two_individuals)
]

fwrite(
  eligibility,
  file.path(JOB_DIR, "eligibility.tsv.gz"),
  sep = "\t",
  na = "NA"
)

eligible_ids <- eligibility[eligible == TRUE, test_id]
dat <- dat[test_id %chin% eligible_ids]
setkey(dat, test_id)
if (TARGET_ASSAY %in% c("RNASeq","ATAC") && MIN_TOTAL_DEPTH == 10L)
  fwrite(dat, file.path(JOB_DIR,"eligible.tsv.gz"),sep="\t")

log_message(
  TARGET_ASSAY, "depth", MIN_TOTAL_DEPTH,
  ":", length(eligible_ids), "eligible SNV-assay tests"
)

if (length(eligible_ids) == 0L) {
  stop("No eligible cross-tissue tests for this assay-depth combination.")
}


source(file.path(dirname(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])), "models.R"))
list2env(estimate_dispersion(),envir=globalenv())
dispersion_result <- data.table(
  assay = TARGET_ASSAY,
  depth = MIN_TOTAL_DEPTH,
  n_groups = length(dispersion_groups),
  converged = dispersion_converged,
  log_phi = log_phi,
  phi = phi,
  rho = rho,
  model_family = MODEL_FAMILY,
  elapsed_seconds = dispersion_seconds,
  warning = paste(unique(dispersion_warnings), collapse = " | ")
)

fwrite(
  dispersion_result,
  file.path(JOB_DIR, "dispersion.tsv"),
  sep = "\t"
)
log_message(
  "Dispersion complete; rho =", signif(rho, 4),
  "; model family =", MODEL_FAMILY
)


invisible(gc())


global_chunk_dir <- file.path(JOB_DIR, "global_chunks")
dir.create(global_chunk_dir, showWarnings = FALSE)

global_chunks <- split(
  eligible_ids,
  ceiling(seq_along(eligible_ids) / GLOBAL_CHUNK_SIZE)
)

log_message(
  "Starting global LRTs with", N_CORES, "cores and",
  length(global_chunks), "chunks"
)

for (i in seq_along(global_chunks)) {
  chunk_file <- file.path(
    global_chunk_dir,
    sprintf("global_%05d.rds", i)
  )

  if (file.exists(chunk_file)) {
    log_message("Skipping completed global chunk", i)
    next
  }

  log_message("Running global chunk", i, "of", length(global_chunks))
  ids <- global_chunks[[i]]

  result_list <- mclapply(
    ids,
    fit_global_lrt,
    mc.cores = N_CORES,
    mc.preschedule = TRUE
  )

  saveRDS(rbindlist(result_list, fill = TRUE), chunk_file)
}

global_chunk_files <- list.files(
  global_chunk_dir,
  pattern = "^global_[0-9]+\\.rds$",
  full.names = TRUE
)
global_results <- rbindlist(lapply(global_chunk_files, readRDS), fill = TRUE)
global_results <- merge(
  global_results,
  technology_flags,
  by = "test_id",
  all.x = TRUE
)

global_results[
  status == "ok" & is.finite(p_value),
  global_FDR := p.adjust(p_value, method = "BH")
]
global_results[, global_heterogeneity_supported :=
  status == "ok" &
  !is.na(global_FDR) &
  global_FDR < GLOBAL_FDR_CUTOFF
]

setorder(global_results, global_FDR, p_value)
fwrite(
  global_results,
  file.path(JOB_DIR, "global_SNV_heterogeneity.tsv.gz"),
  sep = "\t",
  na = "NA"
)

significant_ids <- global_results[
  global_heterogeneity_supported == TRUE,
  test_id
]
log_message(length(significant_ids), "global heterogeneity discoveries")


fit_tissue_followup <- function(id) {
  d <- copy(dat[J(id)])
  d[, tissue := droplevels(factor(tissue))]
  d[, individual := droplevels(factor(individual))]

  fitted <- tryCatch(
    fit_model(
      cbind(alt_count, ref_count) ~ tissue + individual,
      d
    ),
    error = function(e) e
  )

  if (inherits(fitted, "error")) {
    return(list(
      estimates = data.table(),
      contrasts = data.table(
        test_id = id,
        followup_status = "fit_error",
        warning = conditionMessage(fitted)
      )
    ))
  }

  emm <- emmeans(fitted, ~ tissue)

  estimates <- as.data.table(summary(
    emm,
    type = "response",
    infer = c(TRUE, TRUE)
  ))
  setnames(
    estimates,
    old = c("prob", "asymp.LCL", "asymp.UCL", "p.value"),
    new = c(
      "estimated_alt_fraction", "alt_fraction_lower_95_CI",
      "alt_fraction_upper_95_CI", "tissue_AS_p_value"
    ),
    skip_absent = TRUE
  )
  estimates[, test_id := id]

  tissue_names <- levels(d$tissue)
  k <- length(tissue_names)
  contrast_weights <- lapply(seq_len(k), function(j) {
    w <- rep(-1 / (k - 1), k)
    w[[j]] <- 1
    w
  })
  names(contrast_weights) <- paste0(tissue_names, "_vs_rest")

  contrasts <- as.data.table(summary(
    contrast(emm, method = contrast_weights, adjust = "none"),
    infer = c(TRUE, TRUE)
  ))
  contrasts[, tissue := sub("_vs_rest$", "", contrast)]
  setnames(
    contrasts,
    old = c("estimate", "asymp.LCL", "asymp.UCL", "p.value"),
    new = c(
      "log_odds_difference_vs_rest", "contrast_lower_95_CI",
      "contrast_upper_95_CI", "tissue_vs_rest_p_value"
    ),
    skip_absent = TRUE
  )
  contrasts[, test_id := id]

  tissue_technology <- d[, .(
    original_assay = paste(sort(unique(original_assay)), collapse = "+"),
    ref_count = sum(ref_count),
    alt_count = sum(alt_count),
    total_depth = sum(total_depth),
    n_individuals = uniqueN(individual)
  ), by = tissue]

  estimates <- merge(estimates, tissue_technology, by = "tissue", all.x = TRUE)
  contrasts <- merge(contrasts, tissue_technology, by = "tissue", all.x = TRUE)

  list(estimates = estimates, contrasts = contrasts)
}

tissue_chunk_dir <- file.path(JOB_DIR, "tissue_chunks")
dir.create(tissue_chunk_dir, showWarnings = FALSE)

tissue_estimates <- data.table()
tissue_contrasts <- data.table()

if (length(significant_ids) > 0L) {
  tissue_chunks <- split(
    significant_ids,
    ceiling(seq_along(significant_ids) / TISSUE_CHUNK_SIZE)
  )

  for (i in seq_along(tissue_chunks)) {
    chunk_file <- file.path(
      tissue_chunk_dir,
      sprintf("tissue_%05d.rds", i)
    )

    if (file.exists(chunk_file)) {
      log_message("Skipping completed tissue chunk", i)
      next
    }

    log_message("Running tissue chunk", i, "of", length(tissue_chunks))
    followup_list <- mclapply(
      tissue_chunks[[i]],
      fit_tissue_followup,
      mc.cores = N_CORES,
      mc.preschedule = TRUE
    )

    saveRDS(list(
      estimates = rbindlist(lapply(followup_list, `[[`, "estimates"), fill = TRUE),
      contrasts = rbindlist(lapply(followup_list, `[[`, "contrasts"), fill = TRUE)
    ), chunk_file)
  }

  tissue_chunk_files <- list.files(
    tissue_chunk_dir,
    pattern = "^tissue_[0-9]+\\.rds$",
    full.names = TRUE
  )
  tissue_objects <- lapply(tissue_chunk_files, readRDS)
  tissue_estimates <- rbindlist(
    lapply(tissue_objects, `[[`, "estimates"),
    fill = TRUE
  )
  tissue_contrasts <- rbindlist(
    lapply(tissue_objects, `[[`, "contrasts"),
    fill = TRUE
  )

  if ("followup_status" %in% names(tissue_contrasts)) {
    fwrite(
      tissue_contrasts[!is.na(followup_status)],
      file.path(JOB_DIR, "tissue_followup_failures.tsv"),
      sep = "\t",
      na = "NA"
    )
  }
  if ("tissue_vs_rest_p_value" %in% names(tissue_contrasts)) {
    tissue_contrasts <- tissue_contrasts[
      !is.na(tissue) & is.finite(tissue_vs_rest_p_value)
    ]
  } else {
    tissue_contrasts <- data.table()
  }

  if (nrow(tissue_estimates) > 0L) {
    tissue_estimates[, tissue_AS_Holm :=
      p.adjust(tissue_AS_p_value, method = "holm"),
      by = test_id
    ]
  }

  if (nrow(tissue_contrasts) > 0L) {
    tissue_contrasts[, tissue_vs_rest_Holm :=
      p.adjust(tissue_vs_rest_p_value, method = "holm"),
      by = test_id
    ]

    tissue_contrasts[, tissue_vs_rest_assay_BH :=
      p.adjust(tissue_vs_rest_p_value, method = "BH")
    ]
  }

  global_meta <- global_results[, .(
    test_id, variant_id, ref, alt, assay, global_FDR,
    mixed_OCR_technology, original_assays
  )]

  if (nrow(tissue_contrasts) == 0L) {
    tissue_assignments <- data.table()
  } else {
    tissue_assignments <- merge(
      tissue_estimates,
      tissue_contrasts[, .(
        test_id, tissue, log_odds_difference_vs_rest,
        contrast_lower_95_CI, contrast_upper_95_CI,
        tissue_vs_rest_p_value, tissue_vs_rest_Holm,
        tissue_vs_rest_assay_BH
      )],
      by = c("test_id", "tissue"),
      all = TRUE
    )
  }

  if (nrow(tissue_assignments) > 0L) {
  tissue_assignments <- merge(
    tissue_assignments,
    global_meta,
    by = "test_id",
    all.x = TRUE
  )

  tissue_assignments[, allelic_direction := fcase(
    estimated_alt_fraction > 0.5, "ALT-biased",
    estimated_alt_fraction < 0.5, "REF-biased",
    default = "balanced"
  )]

  tissue_assignments[, tissue_assignment_supported :=
    global_FDR < GLOBAL_FDR_CUTOFF &
    tissue_AS_Holm < TISSUE_ALPHA &
    tissue_vs_rest_Holm < TISSUE_ALPHA
  ]

  setorder(tissue_assignments, test_id, tissue)
  fwrite(
    tissue_assignments,
    file.path(JOB_DIR, "SNV_tissue_assignments.tsv.gz"),
    sep = "\t",
    na = "NA"
  )
  }
} else {
  tissue_assignments <- data.table()
}


testable_by_tissue <- unique(
  dat[test_id %chin% eligible_ids, .(test_id, tissue)]
)[, .(
  n_testable_SNV_assay = uniqueN(test_id)
), by = tissue]

if (nrow(tissue_assignments) > 0L) {
  supported_by_tissue <- tissue_assignments[
    tissue_assignment_supported == TRUE,
    .(
      n_supported_tissue_dependent = uniqueN(test_id),
      n_ALT_biased = uniqueN(test_id[allelic_direction == "ALT-biased"]),
      n_REF_biased = uniqueN(test_id[allelic_direction == "REF-biased"])
    ),
    by = tissue
  ]
} else {
  supported_by_tissue <- data.table(
    tissue = character(),
    n_supported_tissue_dependent = integer(),
    n_ALT_biased = integer(),
    n_REF_biased = integer()
  )
}

tissue_summary <- merge(
  testable_by_tissue,
  supported_by_tissue,
  by = "tissue",
  all.x = TRUE
)

count_columns <- c(
  "n_supported_tissue_dependent", "n_ALT_biased", "n_REF_biased"
)
for (column_name in count_columns) {
  set(tissue_summary, which(is.na(tissue_summary[[column_name]])), column_name, 0L)
}

tissue_summary[, proportion_supported :=
  n_supported_tissue_dependent / n_testable_SNV_assay
]
tissue_summary[, `:=`(
  assay = TARGET_ASSAY,
  depth = MIN_TOTAL_DEPTH,
  model_family = MODEL_FAMILY
)]
setorder(tissue_summary, -proportion_supported)

fwrite(
  tissue_summary,
  file.path(JOB_DIR, "tissue_summary.tsv"),
  sep = "\t",
  na = "NA"
)

assay_summary <- data.table(
  assay = TARGET_ASSAY,
  depth = MIN_TOTAL_DEPTH,
  model_family = MODEL_FAMILY,
  rho = rho,
  n_eligible = length(eligible_ids),
  n_model_ok = sum(global_results$status == "ok"),
  n_global_heterogeneity = sum(
    global_results$global_heterogeneity_supported,
    na.rm = TRUE
  ),
  global_fraction = mean(
    global_results$global_heterogeneity_supported,
    na.rm = TRUE
  ),
  n_supported_tissue_assignments = if (nrow(tissue_assignments) > 0L) {
    sum(tissue_assignments$tissue_assignment_supported, na.rm = TRUE)
  } else {
    0L
  },
  n_mixed_OCR_tests = sum(
    global_results$mixed_OCR_technology,
    na.rm = TRUE
  )
)

fwrite(
  assay_summary,
  file.path(JOB_DIR, "assay_summary.tsv"),
  sep = "\t"
)

log_message("Completed", TARGET_ASSAY, "depth", MIN_TOTAL_DEPTH)
print(assay_summary)
