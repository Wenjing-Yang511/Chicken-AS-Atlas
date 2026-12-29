#!/usr/bin/env bash
# bash variants/beagle.sh chr.vcf.gz chromosome NEW_DIR
set -euo pipefail
mkdir "$3"
beagle gt="$1" out="$3/phased" chrom="$2" nthreads=10 impute=false
bcftools index "$3/phased.vcf.gz"
