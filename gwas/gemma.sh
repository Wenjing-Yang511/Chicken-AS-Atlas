#!/usr/bin/env bash
# bash gwas/gemma.sh PLINK_PREFIX cov_gemma.txt NEW_DIR 1 2 ... 33
set -euo pipefail
b=$1 cov=$2 out=$3
shift 3
(( $# > 0 )) || exit 2
[[ $(awk 'NF{n++} END{print n}' "$cov") == $(awk 'END{print NR}' "$b.fam") ]] || exit 2
mkdir "$out"
gemma -bfile "$b" -gk 2 -outdir "$out" -o gemma
for chr in "$@"; do
    [[ $chr =~ ^[0-9]+$ ]] || exit 2
    plink --bfile "$b" --chr-set 33 --chr "$chr" \
        --make-bed --out "$out/chr$chr"
    awk '{print $1,$2}' "$b.fam" > "$out/input.ids"
    awk '{print $1,$2}' "$out/chr$chr.fam" > "$out/current.ids"
    cmp "$out/input.ids" "$out/current.ids"
    gemma -bfile "$out/chr$chr" -k "$out/gemma.sXX.txt" -c "$cov" \
        -lmm 4 -outdir "$out" -o "gemma_chr$chr"
done
awk 'FNR==1 && NR>1 {next} {print}' "$out"/gemma_chr*.assoc.txt > "$out/assoc.txt"
