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
