#!/usr/bin/env bash
# bash variants/filter.sh ref.fa unfiltered_joint.vcf.gz NEW_DIR
set -euo pipefail
ref=$1 vcf=$2 out=$3
mkdir "$out"
# Reject an already flagged source. Applying new thresholds on top of old
# MQ40 flags would silently retain the old exclusions.
bcftools query -f '%FILTER\n' "$vcf" | awk '$1!="PASS" && $1!="." {bad=1}
    END {if(bad){print "Use original unfiltered calls, not a flagged VCF" > "/dev/stderr";exit 1}}'
gatk SelectVariants -R "$ref" -V "$vcf" --select-type-to-include SNP -O "$out/snps.vcf.gz"
gatk VariantFiltration -R "$ref" -V "$out/snps.vcf.gz" \
    --filter-name LowQD   --filter-expression 'QD < 2.0' \
    --filter-name LowMQ   --filter-expression 'MQ < 30.0' \
    --filter-name HighFS  --filter-expression 'FS > 60.0' \
    --filter-name HighSOR --filter-expression 'SOR > 3.0' \
    --filter-name LowMQRS --filter-expression 'MQRankSum < -12.5' \
    --filter-name LowRPRS --filter-expression 'ReadPosRankSum < -8.0' \
    --missing-values-evaluate-as-failing false -O "$out/flagged.vcf.gz"
gatk SelectVariants -R "$ref" -V "$out/flagged.vcf.gz" --exclude-filtered true -O "$out/pass.vcf.gz"
bcftools query -f '%FILTER\n' "$out/flagged.vcf.gz" | LC_ALL=C sort | uniq -c > "$out/filter_counts.txt"
bcftools query -f '%FILTER\n' "$out/pass.vcf.gz" | awk '$1!="PASS"{bad=1}END{exit(bad||!NR)}'
bcftools index -t -f "$out/pass.vcf.gz"
