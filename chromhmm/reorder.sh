#!/usr/bin/env bash
# bash chromhmm/reorder.sh LEARNMODEL_DIR VERIFIED_ORDER.tsv NEW_DIR
set -euo pipefail
mkdir "$3"
for f in "$1"/*_11_segments.bed; do
    name=$(basename "$f" .bed)
    java "-Xmx${HEAP:-80G}" -jar "${CHROMHMM_JAR:?}" Reorder -o "$2" \
        -r "$f" "$3/${name}_reordered.bed" "$1/model_11.txt" "$3"
done
