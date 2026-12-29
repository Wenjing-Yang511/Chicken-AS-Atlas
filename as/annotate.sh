#!/usr/bin/env bash
# bash as/annotate.sh results.tsv exon_or_peak.bed NEW_DIR
set -euo pipefail
mkdir "$3"
awk 'BEGIN{OFS="\t"} NR>1 && $1!="Z" && $1!="W" && $1!="MT" {print $1,$2-1,$2,$0}' "$1" |
    bedtools intersect -a stdin -b "$2" -wa -wb > "$3/overlaps.tsv"

