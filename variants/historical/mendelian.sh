#!/usr/bin/env bash
# bash variants/historical/mendelian.sh parents.vcf.gz offspring.vcf.gz pedigree.txt NEW_DIR
set -euo pipefail
mkdir "$4"
bcftools merge "$1" "$2" -Oz -o "$4/merged.vcf.gz"
bcftools +mendelian "$4/merged.vcf.gz" -T "$3" -m c -m + > "$4/mendelian.vcf"
