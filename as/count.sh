#!/usr/bin/env bash
# bash as/count.sh ref.fa wasp.bam snps.vcf.gz NEW_DIR [peaks.bed]
set -euo pipefail
out=$4
mkdir "$out"
gatk --java-options '-Xmx60g' ASEReadCounter -R "$1" -I "$2" -V "$3" -O "$out/counts.tsv"
if [[ $# == 5 ]]; then
    # Historical point convention (position, position), preserving overlap multiplicity.
    head -1 "$out/counts.tsv" > "$out/peak_counts.tsv"
    awk 'BEGIN{OFS="\t"} NR>1 {print $1,$2,$2,$0}' "$out/counts.tsv" |
        bedtools intersect -a stdin -b "$5" -wa | cut -f4- >> "$out/peak_counts.tsv"
fi
