#!/usr/bin/env bash
# bash raw_reads_processing/peaks.sh ASSAY mapped.bam FRAGMENT_LENGTH NEW_DIR [input.bam]
set -euo pipefail
mark=$1 bam=$2 len=$3 out=$4
[[ $len == NA || $len == 0 ]] && len=100
args=(-f BAM -q 0.01)
case "$mark" in
    ATAC|DNaseSeq) args=(-f BAMPE -q 0.05 --shift -100 --broad) ;;
    H3K27me3) args=(-f BAM -q 0.05 --broad -c "$5") ;;
    H3K4me1|H3K4me3|H3K27ac|CTCF) args+=(-c "$5") ;;
    *) exit 2 ;;
esac
if [[ $mark != ATAC && $mark != DNaseSeq ]]; then
    if (( $(samtools view -c "$bam") > $(samtools view -c "$5") )); then
        args+=(--scale-to large)
    fi
fi
mkdir "$out"
macs2 callpeak -t "$bam" -n "$mark" --outdir "$out" -g 1041122857 \
    --nomodel --extsize "$len" --keep-dup all "${args[@]}"
