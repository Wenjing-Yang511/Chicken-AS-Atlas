#!/usr/bin/env bash
# bash as/annotate.sh results.tsv exon_or_peak.bed NEW_DIR
set -euo pipefail
mkdir "$3"
# Output has no header. Drop the three leading point fields to recover the result columns.
awk 'BEGIN{OFS="\t"} NR>1 && $1!="Z" && $1!="W" && $1!="MT" {print $1,$2,$2,$0}' "$1" |
    bedtools intersect -a stdin -b "$2" -wa -wb > "$3/overlaps.tsv"
