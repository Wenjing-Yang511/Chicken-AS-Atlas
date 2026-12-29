This repository contains analysis code for the paper *Tissue context shapes allele-specific chromatin and transcriptional regulation in the chicken genome* by Yang et al.

## Contents

- `raw_reads_processing/` — Raw read processing and peak calling
- `variants/` — Variant calling, filtering, phasing and parental allele assignment
- `as/` — WASP mapping bias correction, site-level allelic imbalance and gene-level allele-specific expression
- `chromhmm/` — Chromatin state annotation with ChromHMM
- `sequence/` — Sequence modeling with LS-GKM and prediction of allelic effects with deltaSVM
- `gwas/` — GWAS of Marek’s disease mortality, variance estimation and conditional analysis
- `analysis/` — Cross-tissue heterogeneity, matched downsampling, expression-matched enrichment, TWAS and differential expression with DESeq2
