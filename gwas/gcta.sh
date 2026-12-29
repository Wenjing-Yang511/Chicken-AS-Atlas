#!/usr/bin/env bash
# bash gwas/gcta.sh PLINK_PREFIX assoc.txt gwas.phen 5PCs.txt GenerationTest.covar NEW_DIR [cojo.ma]
set -euo pipefail
b=$1 assoc=$2 out=$6
mkdir "$out"
for chr in 1 16; do
    awk -v c="$chr" 'NR==1 {for(i=1;i<=NF;i++) if($i=="p_lrt") p=i; if(!p)exit 2; next}
        $1==c && $p~/^[0-9]/ && $p<1.985545e-6 {print $2}' "$assoc" | sort -u > "$out/chr$chr.snplist"
    test -s "$out/chr$chr.snplist"
    gcta64 --bfile "$b" --extract "$out/chr$chr.snplist" --make-grm --autosome-num 33 \
        --thread-num 4 --out "$out/chr${chr}_sig"
done
cat "$out/chr1.snplist" "$out/chr16.snplist" > "$out/significant.snplist"
gcta64 --bfile "$b" --exclude "$out/significant.snplist" --make-grm \
    --autosome-num 33 --thread-num 4 --out "$out/grm_rest"
printf '%s\n' "$out/chr1_sig" "$out/chr16_sig" "$out/grm_rest" > "$out/multi_grm.txt"
gcta64 --reml --mgrm "$out/multi_grm.txt" --pheno "$3" --qcovar "$4" --covar "$5" \
    --reml-no-lrt --autosome-num 33 --thread-num 4 --out "$out/significant_snp_greml"
if [[ $# == 7 ]]; then
    echo rs316386637 > "$out/lead.snplist"
    gcta64 --bfile "$b" --cojo-file "$7" --cojo-cond "$out/lead.snplist" --out "$out/conditional"
fi
