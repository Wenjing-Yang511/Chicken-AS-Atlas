#!/usr/bin/env bash
# bash chromhmm/states.sh BAM_DIR INPUT_CONTROL_DIR NEW_DIR [state_count]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
out=$3 n=${4:-11}
mkdir "$out"
hmm() { java "-Xmx${HEAP:-200G}" -jar "${CHROMHMM_JAR:?}" "$@"; }
hmm BinarizeBam -gzip -mixed -c "$2" "$here/sizes.tsv" "$1" "$here/marks.tsv" "$out/binary"
for label in CA CB; do
    mkdir "$out/$label"
    cp "$out/binary/"*_"$label"_*binary.txt.gz "$out/$label/"
    hmm LearnModel -p 24 -l "$here/sizes.tsv" "$out/$label" "$out/model_$label" "$n" GRCg7b
done
