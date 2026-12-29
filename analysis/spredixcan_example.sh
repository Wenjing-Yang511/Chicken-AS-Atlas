#!/usr/bin/env bash
# bash analysis/spredixcan_example.sh SPrediXcan.py model_dir harmonized_GWAS.tsv.gz NEW_DIR
set -euo pipefail
tool=$1 models=$2 gwas=$3 out=$4
mkdir "$out"
shopt -s nullglob
dbs=("$models"/ChickenGTEx_V1_*_mRNA_ElasticNet_model_filtered_signif.db)
(( ${#dbs[@]} > 0 )) || exit 1
for db in "${dbs[@]}"; do
    stem=$(basename "$db" .db)
    cov="${db%_model_filtered_signif.db}_models_covariances.gz"
    [[ -s "$cov" ]] || { echo "Missing $cov" >&2; exit 1; }
    python3 "$tool" --model_db_path "$db" --covariance "$cov" \
        --gwas_file "$gwas" --snp_column rs --effect_allele_column allele1 \
        --non_effect_allele_column allele0 --beta_column beta --se_column se \
        --output_file "$out/$stem.csv"
done
