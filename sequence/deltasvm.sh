#!/usr/bin/env bash
# bash sequence/deltasvm.sh full.model.txt 11_mer.fa ref.fa alt.fa NEW_DIR
set -euo pipefail
: "${DELTASVM_PL:?Set DELTASVM_PL to deltasvm.pl}"
mkdir "$5"
gkmpredict "$2" "$1" "$5/weights.txt"
perl "$DELTASVM_PL" "$3" "$4" "$5/weights.txt" "$5/deltaSVM.tsv"
