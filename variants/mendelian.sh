#!/usr/bin/env bash
# bash variants/mendelian.sh pass.vcf.gz LINE6_ID LINE7_ID NEW_DIR F1_ID [F1_ID ...]
# Autosomal diploid inheritance. Parent order defines the count orientation.
set -euo pipefail
[[ $# -ge 5 ]] || exit 2
vcf=$1 l6=$2 l7=$3 out=$4
shift 4
mkdir "$out"
printf '%s\n' "$l6" "$l7" "$@" > "$out/requested.txt"
bcftools query -l "$vcf" > "$out/available.txt"
awk 'NR==FNR{a[$1]=1;next} !($1 in a)||seen[$1]++||$1!~/^[A-Za-z0-9_.-]+$/{exit 1}' \
    "$out/available.txt" "$out/requested.txt"
regions=$(printf '%s,' {1..39})
bcftools view -r "${regions%,}" -f PASS -m2 -M2 -v snps -Oz -o "$out/autosomes.vcf.gz" "$vcf"
bcftools index -t "$out/autosomes.vcf.gz"
printf 'sample\theterozygous\tconsistent_het\toriented_het\n' > "$out/counts.tsv"
for child in "$@"; do
    prefix="$out/$child"
    bcftools view -s "$child,$l6,$l7" -Ou "$out/autosomes.vcf.gz" |
        bcftools view -i 'GT[0]="het"' -Oz -o "$prefix.het.vcf.gz"
    bcftools +mendelian2 "$prefix.het.vcf.gz" -p "$child,$l6,$l7" -m gEMS -Oz -o "$prefix.consistent.vcf.gz"
    # Sample order is child, Line 6, Line 7. Require opposite homozygotes for orientation.
    bcftools view -i '(GT[1]="RR" && GT[2]="AA") || (GT[1]="AA" && GT[2]="RR")' \
        "$prefix.consistent.vcf.gz" -Oz -o "$prefix.oriented.vcf.gz"
    bcftools view -s "$child" -Oz -o "$prefix.count.vcf.gz" "$prefix.oriented.vcf.gz"
    bcftools index -t "$prefix.count.vcf.gz"
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "$prefix.oriented.vcf.gz" |
        awk 'BEGIN{OFS="\t"; print "contig","position","ref","alt","base6","base7"}
        {if($6~/^0[|\/]0$/)print $1,$2,$3,$4,$3,$4;else print $1,$2,$3,$4,$4,$3}' > "$prefix.bases.tsv"
    printf '%s' "$child" >> "$out/counts.tsv"
    for type in het consistent oriented; do
        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$prefix.$type.vcf.gz" > "$prefix.$type.sites"
        awk 'END{printf "\t%d",NR}' "$prefix.$type.sites" >> "$out/counts.tsv"
    done
    printf '\n' >> "$out/counts.tsv"
done
for type in het consistent oriented; do
    LC_ALL=C sort -u "$out"/*."$type".sites > "$out/union.$type.tsv"
done
