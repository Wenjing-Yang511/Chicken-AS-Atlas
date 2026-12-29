# Chicken allele-specific regulation across 22 tissues

Core commands for read processing, variant calling, WASP remapping, allele-specific tests, ChromHMM, LS-GKM, deltaSVM and mortality GWAS.

## Which variant workflow to use

| Purpose | Directory | Site selection |
| --- | --- | --- |
| Inspect the historical study commands | [variants/historical](variants/historical/) | The original F1 workflow flagged MQ < 40 and other criteria, including QUAL < 30. SNP selection did not require PASS. |
| Evaluate the six filters described in the Methods draft | [variants](variants/) | The alternative implementation uses MQ < 30 and requires PASS. It also changes joint genotyping and inheritance checks. |

The commands below use the Methods implementation. It has not been run on the study data. The two workflows can yield different sites. Neither example establishes the provenance of genotypes for additional birds or reproduces the complete atlas on its own.

This collection documents the main software calls for the Line 6 × Line 7 chicken study. It contains independent command examples adapted from research scripts. Cluster submission, sample staging, figure generation and downstream enrichment analyses are outside its scope. No individual genotypes, phenotypes, sequence data, trained models or third-party software are distributed.

Use Bash 4.4 or later on Linux, R and the tools listed below. Run commands from the repository root. The first comment of each script gives its arguments. Supply a fresh output directory for each invocation. Paths in the examples refer to user-supplied inputs. Check genome builds, contig naming, indexes, sample identities and allele orientation before combining outputs. The atlas uses GRCg7b. The mortality GWAS uses GRCg6a.

## Read processing

Use Trim Galore, BWA, STAR, SAMtools, BEDTools and MACS2. Supply a BWA-indexed genomic FASTA or a STAR genome directory and the 60-mer mappability BED. Use paired reads for ATAC-seq and DNase-seq, single reads for the ChIP-seq example and paired reads for RNA-seq. Supply the estimated fragment length in bp for peak calling and a matched input BAM for ChIP-seq. The example estimates relative library depth from BAM record counts in place of intermediate tagAlign line counts.

    bash reads/map.sh RNA STAR_index k60.bed rna R1.fq.gz R2.fq.gz
    bash reads/map.sh SE genome.fa k60.bed chip reads.fq.gz
    bash reads/peaks.sh H3K27ac chip/mapped.bam "$FRAGLEN" peaks input.bam

## Allelic counts and tests

Prepare phased VCFs by chromosome with Beagle and BCFtools if needed. Convert them to WASP HDF5 inputs with snp2h5. Set WASP_ROOT to the installation containing mapping/ and snp2h5/. Supply the sample list matching the phased calls. The archived WASP script uses BWA-MEM for remapping, including RNA reads initially aligned with STAR. It also requires Picard, Python and SAMtools.

    bash variants/beagle.sh chr1.vcf.gz 1 phase1
    bash variants/phase.sh chromhmm/sizes.tsv h5 phase1/phased.vcf.gz
    bash as/wasp.sh PE rna/mapped.bam CA genome.fa h5 samples.txt bias
    bash as/count.sh genome.fa bias/wasp.bam inheritance/CA.count.vcf.gz counts
    Rscript as/test.R RNA counts/counts.tsv tested.tsv
    bash as/annotate.sh tested.tsv protein_coding_exons.bed annotated

Use phasing inputs for the corresponding bird and the indexed counting VCF from the variant module below. The phasing example illustrates one chromosome. Pass all relevant phased VCFs together for genome-wide work. For chromatin, add the dataset peak BED as the fifth argument to count.sh and use the peak-overlapping records.

    bash as/count.sh genome.fa chip_wasp.bam inheritance/CA.count.vcf.gz chip_counts peaks.bed
    Rscript as/test.R chromatin chip_counts/peak_counts.tsv chip_tested.tsv

GATK ASEReadCounter provides REF and ALT counts. Each allele must have at least three reads and at least 10% of the total. The two-sided binomial null is 0.5. Within each dataset, 1,000 simulations preserve per-site depth. Each simulation scans thresholds in increments of 0.00001 until the first excess over the target ratio of simulated to observed discoveries. The mean of defined cutoffs is used, with targets of 0.05 for RNA and 0.10 for chromatin. An undefined cutoff remains NA. Simulations can be computationally expensive.

The archived overlap scripts use point records with both BED endpoints set to the reported position. This preserves the historical boundary convention. Multiple overlaps can produce repeated annotations. RNA exon annotation follows testing. Exclude Z, W and MT during annotation. For the primary atlas use 43 RNA datasets, excluding CB bone marrow, and 237 chromatin datasets. The separate gene-body examples are outside the exon atlas. Final atlas assembly and release formatting are separate steps.

For gene-level ASE, supply a coordinate-sorted WASP BAM and a headerless SAMPLE.sites file with one row per site and gene in this sample. Columns are contig, one-based position, Line 6 base, Line 7 base, Line 6 count, Line 7 count and gene ID. Use whitespace-free IDs and unique fragment names within each contig. Compile with GCC and HTSlib. Run in a fresh working directory containing the sites file.

    g++ -O3 -std=c++17 as/fragments.cpp -lhts -o count
    ./count SAMPLE bias/wasp.bam
    Rscript as/genes.R SAMPLE.genes ase.tsv

The counter groups observations by query name within a contig, counts a concordant fragment once per gene and excludes conflicting haplotype assignments from the test. Inspect SAMPLE.diff and SAMPLE.qc for discrepancies with site counts. The R script performs two-sided binomial tests and Benjamini–Hochberg adjustment within one sample. Interpret direction for genes with FDR at most 0.05.

## Chromatin states

Set CHROMHMM_JAR to ChromHMM 1.26. Provide mappability-filtered BAMs and input controls matching marks.tsv. The ATAC label covers both ATAC-seq and DNase-seq. The matrix contains 43 accessibility profiles and 44 profiles for each of four histone marks. Hypothalamus lacks the CA accessibility profile. CA and CB are replicate labels for shell gland, which came from female birds.

    bash chromhmm/states.sh filtered_bams input_controls states 11
    bash chromhmm/reorder.sh states/model_CA verified_order.tsv ordered_CA

LearnModel runs separately for CA and CB. The included order1.tsv and order2.tsv map original state numbers to reported numbers for the study CA and CB fits. Verify emissions and state identities before applying any mapping to a new fit. Changing the fit can permute states. HEAP controls the Java memory ceiling.

## Sequence models

Prepare one positive peak BED per assay and tissue. Use gkmSVM and the study-specific masked GRCg7b BSgenome package, or provide prepared positive and matched negative FASTAs directly. The R example requests one background sequence per positive with ten trials. Use LS-GKM gkmtrain and gkmpredict on PATH. The full model and ten held-out fold predictions are separate outputs.

    Rscript sequence/background.R positives.bed training
    bash sequence/lsgkm.sh training/positive.fa training/negative.fa model external.fa
    bash sequence/deltasvm.sh model/full.model.txt 11_mer.fa ref.fa alt.fa scores

The external FASTA is optional. For the independent ATAC-seq evaluation, the liver and breast muscle models were trained on DNase-seq and the jejunum model on ATAC-seq. Set DELTASVM_PL to the original deltasvm.pl script. Provide the 11-mer FASTA and matched REF and ALT sequence windows in the same order and orientation. Harmonize scores with parental alleles before comparing with log2(Line 6 / Line 7).

## Mortality GWAS

Use PLINK, GEMMA 0.98.1 and GCTA 1.95. Supply quality-controlled PLINK files with the mortality phenotype, a numeric headerless GEMMA covariate matrix in FAM order including an intercept, generation/test indicators and five PCs, and ID-keyed GCTA phenotype and covariate files. Verify the covariate order independently. The example checks row counts and sample order after chromosome extraction.

    bash gwas/gemma.sh genotype cov_gemma.txt association {1..33}
    bash gwas/gcta.sh genotype association/assoc.txt gwas.phen 5PCs.txt GenerationTest.covar variance cojo.ma

GEMMA estimates the standardized relationship matrix genome-wide and fits the mixed model by chromosome. Use p_lrt. The study threshold of 1.985545e-6 selects 34 chromosome 1 and 1,106 chromosome 16 variants in the study data. Check these counts before interpreting the joint variance components for the two sets and remaining markers. The optional final argument is a harmonized GCTA summary file for conditioning on rs316386637. Imputation, phenotype preparation, TWAS and plotting are outside this collection.

## Variant calling and inheritance checks

Use GATK 4.5.0.0 and BCFtools 1.19 with the available +mendelian2 plugin. Start with GRCg7b coordinate-sorted BAMs with sample read groups, an indexed FASTA with dictionary and an indexed known-sites VCF. Process each available parent and F1 identically. Joint genotyping here includes both parents to distinguish homozygous reference from missing calls. This implementation choice can change cohort-level site annotations. Supply actual VCF sample IDs. The example uses CA and CB only.

    for bird in L6 L7 CA CB; do
        bash variants/gatk.sh prepare genome.fa "prep_$bird" "$bird.bam" known.vcf.gz
    done
    for chr in {1..39}; do
        for bird in L6 L7 CA CB; do
            bash variants/gatk.sh call genome.fa "call_${bird}_$chr" "prep_$bird/recal.bam" "$chr"
        done
        bash variants/gatk.sh joint genome.fa "joint_$chr" "$chr" call_{L6,L7,CA,CB}_"$chr"/sample.g.vcf.gz
    done
    bash variants/gatk.sh merge genome.fa cohort joint_{1..39}/joint.vcf.gz
    bash variants/mendelian.sh cohort/qc/pass.vcf.gz L6 L7 inheritance CA CB

The merge step invokes filter.sh. To start from a compatible unfiltered family VCF instead, run the following once in a new directory.

    bash variants/filter.sh genome.fa unfiltered_joint.vcf.gz qc
    bash variants/mendelian.sh qc/pass.vcf.gz L6 L7 inheritance CA CB

Each filter runs independently. A site fails if QD < 2, MQ < 30, FS > 60, SOR > 3, MQRankSum < −12.5 or ReadPosRankSum < −8. Equality passes. Missing annotations alone do not trigger a failure. No QUAL threshold is added. The filter accepts only unflagged input, saves FILTER combinations, excludes failed records and verifies PASS status. Site MQ differs from the per-read mapping quality used in read processing.

The inheritance step uses biallelic autosomal SNVs with numeric contigs 1–39. It checks each child separately under diploid inheritance. A consistent heterozygote with two opposite homozygous parents can be assigned to Line 6 and Line 7. This orientation requirement is stricter than Mendelian consistency alone.

- counts.tsv reports per-child heterozygous, Mendelian-consistent and parentally oriented counts.
- union.het.tsv represents heterozygosity in at least one supplied F1. Union tables count each chromosome, position, REF and ALT once. Never use the union to assert heterozygosity in every bird.
- Each child has a separate indexed count.vcf.gz and bases.tsv. Use only the matching child’s VCF in ASEReadCounter. The allele table provides the parental orientation for gene-level counting.

## Source notes


These scripts replace local paths and scheduler settings with positional arguments. They have not been validated as a complete reproduction workflow. The main source scripts were as follows.

| Module | Study scripts or records |
| --- | --- |
| reads | Raw_read_process.sh, 0_QC_Mapping_RNA_seq.sh |
| variants | GATK preparation and calling adapted from gatk_call.smk. New filtering and trio logic based on the Methods draft. Phasing notes from 2_WASP.sh |
| as | 2_WASP.sh, ASEReadCounter.sh, FDR_simulation.R, FDR_simulation_RNA.R, RNA_format.sh, Epi_format.sh, count.cpp, compare.R |
| chromhmm | BinarizeBam.sh, LearnModel.sh, reorder.sh, cellmarkfile.noCTCF.tsv, replicate order files |
| sequence | prepare_neg_pos_sets.R, 02_run_lsgkm.sh, 03_lsgkm_cross_vali.sh, 04_generate_kmer_wights.sh, run_deltaSVM.sh |
| gwas | 4_gwas.sh, GEMMA command logs, run_greml.sh, conditional_analysis.R |
