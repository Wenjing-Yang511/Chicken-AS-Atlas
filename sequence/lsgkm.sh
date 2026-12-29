#!/usr/bin/env bash
# bash sequence/lsgkm.sh positive.fa negative.fa NEW_DIR [external.fa]
set -euo pipefail
pos=$1 neg=$2 out=$3
mkdir "$out"
# Explicit equivalents of the study defaults, checked against model headers.
opts=(-l 11 -k 7 -d 3 -T 16)
gkmtrain "${opts[@]}" "$pos" "$neg" "$out/full"
for fold in {1..10}; do
    gkmtrain -x 10 -i "$fold" "${opts[@]}" "$pos" "$neg" "$out/cv_$fold"
done
if [[ $# == 4 ]]; then
    gkmpredict "$4" "$out/full.model.txt" "$out/external.tsv"
fi
