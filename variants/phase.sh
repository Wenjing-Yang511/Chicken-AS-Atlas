#!/usr/bin/env bash
# bash variants/phase.sh sizes.tsv NEW_DIR phased_chr1.vcf.gz [...]
set -euo pipefail
sizes=$1 out=$2
shift 2
mkdir "$out"
"${WASP_ROOT:?}/snp2h5/snp2h5" --chrom "$sizes" --format vcf \
    --snp_index "$out/snp_index.h5" --snp_tab "$out/snp_tab.h5" --haplotype "$out/haps.h5" "$@"
