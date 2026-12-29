| Script | Analysis |
| --- | --- |
| `raw_reads_processing/map.sh` | Read trimming, alignment and filtering |
| `raw_reads_processing/peaks.sh` | Peak calling |
| `variants/gatk.sh`, `variants/filter.sh` | BAM preprocessing, variant calling, joint genotyping and SNP filtering |
| `variants/mendelian.sh` | Mendelian consistency and parental allele assignment |
| `variants/beagle.sh` | Genotype phasing with Beagle |
| `variants/phase.sh` | Preparation of phased genotypes for WASP |
| `as/wasp.sh` | WASP remapping to reduce allelic mapping bias |
| `as/count.sh` | Allele-specific read counting at heterozygous SNVs |
| `as/test.R` | Site-level allelic imbalance testing and FDR estimation |
| `as/annotate.sh` | Annotation of allele-specific sites |
| `as/fragments.cpp` | Fragment counting by gene and parental haplotype |
| `as/genes.R` | Gene-level allele-specific expression testing |
| `chromhmm/states.sh` | Chromatin state inference with ChromHMM |
| `chromhmm/reorder.sh` | Chromatin state renumbering |
| `sequence/background.R` | Matched background sequence selection |
| `sequence/lsgkm.sh` | LS-GKM model training, cross-validation and prediction |
| `sequence/deltasvm.sh` | Prediction of allelic effects with deltaSVM |
| `gwas/gemma.sh` | Genome-wide association analysis of Marek’s disease mortality |
| `gwas/gcta.sh` | Variance component estimation and conditional association analysis |
| `analysis/heterogeneity.R`, `analysis/models.R` | Cross-tissue heterogeneity testing (Fig. 4, Tables S7–S9) |
| `analysis/downsample.R` | Tissue matching and RNA-seq downsampling to open-chromatin read depths (Table S10) |
| `analysis/enrichment.R` | Enrichment of concordant AS SNVs near ASE genes using expression-matched controls (Fig. S10) |
| `analysis/spredixcan_example.sh` | Example S-PrediXcan invocation for tissue-specific models |
| `analysis/twas.R` | Transcriptome-wide FDR adjustment within each tissue and candidate interval selection (Fig. 6c, Table S15) |
| `analysis/deseq2.R` | Pooled and three-group DESeq2 analyses of spleen RNA-seq data (Fig. 6d, Table S16) |
