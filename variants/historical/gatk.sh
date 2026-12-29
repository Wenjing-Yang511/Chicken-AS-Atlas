#!/usr/bin/env bash
# bash variants/historical/gatk.sh MODE ref.fa NEW_DIR inputs...
set -euo pipefail
mode=$1 ref=$2 out=$3
shift 3
mkdir "$out"
case "$mode" in
    prepare) # coordinate-sorted BAM with sample read groups, known sites VCF
        gatk MarkDuplicates -I "$1" -O "$out/dedup.bam" -M "$out/metrics.txt" \
            --REMOVE_DUPLICATES true --CREATE_INDEX true
        gatk BaseRecalibrator -R "$ref" -I "$out/dedup.bam" --known-sites "$2" -O "$out/recal.table"
        gatk ApplyBQSR -R "$ref" -I "$out/dedup.bam" --bqsr-recal-file "$out/recal.table" -O "$out/recal.bam"
        ;;
    call) # recalibrated BAM, chromosome
        gatk HaplotypeCaller -R "$ref" -I "$1" -L "$2" -ERC GVCF -O "$out/sample.g.vcf.gz"
        ;;
    joint) # chromosome, one gVCF per sample
        chr=$1; shift
        inputs=()
        for v in "$@"; do inputs+=(-V "$v"); done
        gatk GenomicsDBImport -R "$ref" -L "$chr" "${inputs[@]}" --reader-threads 12 \
            --batch-size 50 --genomicsdb-workspace-path "$out/db"
        gatk GenotypeGVCFs -R "$ref" -V "gendb://$out/db" -O "$out/joint.vcf.gz"
        ;;
    merge) # chromosome VCFs from one cohort
        inputs=()
        for v in "$@"; do inputs+=(-I "$v"); done
        gatk MergeVcfs "${inputs[@]}" -O "$out/combined.vcf.gz"
        gatk VariantFiltration -R "$ref" -V "$out/combined.vcf.gz" \
            --filter-expression 'QD < 2.0 || QUAL < 30.0 || SOR > 3.0 || MQ < 40.0 || FS > 60.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0' \
            --filter-name my_filters -O "$out/flagged.vcf.gz"
        # Preserve FILTER flags as in the source selection command.
        gatk SelectVariants -R "$ref" -V "$out/flagged.vcf.gz" --select-type-to-include SNP -O "$out/snps.vcf.gz"
        ;;
    *) exit 2 ;;
esac
