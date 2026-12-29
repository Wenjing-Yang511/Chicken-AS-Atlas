# Historical variant commands

These examples document the archived commands. Run from the repository root. The parent and offspring VCFs must be indexed and use matching contig names. The genotype table for parents.R is a separate input.

    bash variants/historical/gatk.sh prepare genome.fa bird1 bird1.bam known.vcf.gz
    bash variants/historical/gatk.sh call genome.fa bird1_chr1 bird1/recal.bam 1
    bash variants/historical/gatk.sh joint genome.fa cohort_chr1 bird1_chr1/sample.g.vcf.gz bird2_chr1/sample.g.vcf.gz
    bash variants/historical/gatk.sh merge genome.fa cohort cohort_chr*/joint.vcf.gz
    bash variants/historical/mendelian.sh parents/snps.vcf.gz cohort/snps.vcf.gz pedigree.txt inheritance
    Rscript variants/historical/parents.R genotypes.tsv informative.tsv

Use the BCFtools +mendelian plugin with a matching trio file. The separate parents.R example represents the archived CA/CB comparison for opposite parental homozygotes. Supply joined biallelic genotypes as ALT dosages (0, 1, 2) with the header contig, position, ref, alt, Line6, Line7, CA, CB, separated by tabs. This example covers the male pair only. Check female sample assignments separately.

The FILTER column records flags. Selecting SNPs preserves flagged records. Do not treat this output as PASS-only.
