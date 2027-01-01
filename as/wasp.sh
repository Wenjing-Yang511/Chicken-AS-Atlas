#!/usr/bin/env bash
# bash as/wasp.sh RNA|PE|SE mapped.bam BIRD reference.fa_OR_STAR_index H5_DIR samples.txt NEW_DIR
# RNA: paired-end RNA-seq, using the original STAR version and index. PE/SE: chromatin.
set -euo pipefail
mode=$1 bam=$2 bird=$3 ref=$4 h5=$5 samples=$6 out=$7
tools="${WASP_ROOT:?Set WASP_ROOT to the WASP installation}/mapping"
case "$mode" in
    RNA|PE) set -- --is_paired_end; fq=("$out/lib.remap.fq1.gz" "$out/lib.remap.fq2.gz") ;;
    SE) set --; fq=("$out/lib.remap.fq.gz") ;;
    *) exit 2 ;;
esac
if [[ $mode == RNA ]]; then
    [[ -s "$ref/Genome" && -s "$ref/SA" ]] || { echo "RNA requires a STAR index directory" >&2; exit 2; }
    star=${STAR_BIN:-STAR}
    command -v "$star" >/dev/null || { echo "Cannot find STAR: $star" >&2; exit 2; }
fi
mkdir "$out"
picard AddOrReplaceReadGroups --INPUT "$bam" --OUTPUT "$out/lib.bam" \
    --RGLB "$bird" --RGPL IL --RGPU "$bird" --RGSM "$bird" --VALIDATION_STRINGENCY SILENT
python3 "$tools/find_intersecting_snps.py" --is_sorted "$@" --output_dir "$out" \
    --snp_tab "$h5/snp_tab.h5" --snp_index "$h5/snp_index.h5" --haplotype "$h5/haps.h5" \
    --samples "$samples" "$out/lib.bam"
if [[ $mode == RNA ]]; then
    "$star" --runThreadN "${SLURM_CPUS_PER_TASK:-12}" --genomeDir "$ref" \
        --readFilesIn "${fq[@]}" --readFilesCommand zcat --outFileNamePrefix "$out/STAR_" \
        --outSAMtype BAM SortedByCoordinate --outFilterType BySJout \
        --outFilterMultimapNmax 20 --outFilterMismatchNmax 999 --alignIntronMin 20 \
        --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 \
        --limitBAMsortRAM 48000000000 --outBAMsortingThreadN 4
    mv "$out/STAR_Aligned.sortedByCoord.out.bam" "$out/remap.bam"
else
    bwa mem -M -t 12 -R "@RG\tID:$bird\tSM:$bird\tLB:$bird\tPL:ILLUMINA" "$ref" "${fq[@]}" |
        samtools sort -o "$out/remap.bam" -
fi
samtools index "$out/remap.bam"
python3 "$tools/filter_remapped_reads.py" "$out/lib.to.remap.bam" "$out/remap.bam" "$out/pass.bam"
samtools merge "$out/merged.bam" "$out/pass.bam" "$out/lib.keep.bam"
samtools sort -o "$out/wasp.bam" "$out/merged.bam"
samtools index "$out/wasp.bam"
