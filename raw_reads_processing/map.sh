#!/usr/bin/env bash
# bash raw_reads_processing/map.sh RNA|PE|SE reference.fa_OR_STAR_index k60.bed NEW_DIR R1.fq.gz [R2.fq.gz]
set -euo pipefail
mode=$1 ref=$2 mask=$3 out=$4
shift 4
case "$mode:$#" in
    RNA:2|PE:2) paired=(--paired) ;;
    SE:1) paired=() ;;
    *) echo "Check mode and FASTQ count" >&2; exit 2 ;;
esac
mkdir "$out"
trim_galore -q 30 --cores 12 "${paired[@]}" -o "$out" "$@"
if [[ $mode == SE ]]; then
    fq=("$out"/*_trimmed.f*q.gz)
else
    fq=("$out"/*_val_1.f*q.gz "$out"/*_val_2.f*q.gz)
fi
for f in "${fq[@]}"; do test -s "$f"; done
if [[ $mode == RNA ]]; then
    STAR --runThreadN 24 --genomeDir "$ref" --readFilesIn "${fq[@]}" \
        --readFilesCommand zcat --outFileNamePrefix "$out/" --outFilterType BySJout \
        --outFilterMultimapNmax 20 --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 \
        --outFilterMismatchNmax 999 --alignIntronMin 20 --outSAMtype BAM SortedByCoordinate
    samtools view -b -q 30 "$out/Aligned.sortedByCoord.out.bam" > "$out/filtered.bam"
else
    id=$(basename "$out")
    bwa mem -M -t 12 -R "@RG\tID:$id\tSM:$id\tPL:ILLUMINA" "$ref" "${fq[@]}" |
        samtools view -b -q 30 - | samtools sort -n -o "$out/name.bam" -
    samtools fixmate -m "$out/name.bam" "$out/fix.bam"
    samtools sort -o "$out/coord.bam" "$out/fix.bam"
    samtools markdup -r "$out/coord.bam" "$out/filtered.bam"
fi
bedtools intersect -abam "$out/filtered.bam" -b "$mask" -wa > "$out/mapped.bam"
samtools index "$out/mapped.bam"
