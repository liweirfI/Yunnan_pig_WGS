#!/usr/bin/env bash
# 07_filter_release.sh -- the two deposited VCFs.
# Methods: "Variant Filtration and Annotation"; Data Records.
#   yunnan234.all.vcf.gz      biallelic records with an alternative allele among the kept samples; AC/AN/AF recomputed
#                             from their genotypes; duplicate records kept once; GATK hard filters written to FILTER
#                             (records are flagged, not removed); FORMAT GT:AD:DP:GQ
#   yunnan234.release.vcf.gz  FILTER = PASS and genotype missing rate <= MAX_MISS; no allele-frequency filter
# Half calls (./1) are set to missing. Per chromosome; needs the BCFtools plugins fill-tags and setGT.
source "$(dirname "$0")/00_config.sh"

RAW_VCF=$D_VCF/yunnan234_raw.vcf.gz
KEEP=$D_FILTER/keep_samples.txt
if [[ -n $KEEP_SAMPLES ]]; then cp "$KEEP_SAMPLES" "$KEEP"; else read_samples | cut -f1 > "$KEEP"; fi

# bcftools expressions; a missing annotation passes, as in GATK VariantFiltration
IS_SNP='strlen(REF)=1 && strlen(ALT)=1'
IS_INDEL='(strlen(REF)>1 || strlen(ALT)>1)'
SNP_EXPR='QD<2 || FS>60 || MQ<40 || MQRankSum<-12.5 || ReadPosRankSum<-8 || SOR>3'
INDEL_EXPR='QD<2 || FS>200 || ReadPosRankSum<-20 || SOR>10'
KEEP_INFO='^INFO/AC,INFO/AN,INFO/AF,INFO/QD,INFO/FS,INFO/MQ,INFO/MQRankSum,INFO/ReadPosRankSum,INFO/SOR'

: > "$D_FILTER/all.list"; : > "$D_FILTER/release.list"
while IFS=$'\t' read -r chr len alias order; do
    all=$D_FILTER/chr${chr}.all.vcf.gz
    rel=$D_FILTER/chr${chr}.release.vcf.gz
    echo "$all" >> "$D_FILTER/all.list"; echo "$rel" >> "$D_FILTER/release.list"
    [[ -s $rel ]] && continue
    "$BCFTOOLS" view -r "$chr" -S "$KEEP" -m2 -M2 -Ou "$RAW_VCF" \
        | "$BCFTOOLS" +setGT -Ou -- -t ./x -n . \
        | "$BCFTOOLS" +fill-tags -Ou -- -t AC,AN,AF \
        | "$BCFTOOLS" view -Ou -i 'AC>0 && AC<AN' \
        | "$BCFTOOLS" annotate -Ou -x FILTER --set-id '%CHROM:%POS:%REF:%FIRST_ALT' \
        | "$BCFTOOLS" annotate -Ou -x "$KEEP_INFO" \
        | "$BCFTOOLS" annotate -Ou -x '^FORMAT/GT,FORMAT/AD,FORMAT/DP,FORMAT/GQ' \
        | "$BCFTOOLS" norm -Ou -d exact \
        | "$BCFTOOLS" filter -Ou -m+ -s SnpHardFilter -e "$IS_SNP && ($SNP_EXPR)" \
        | "$BCFTOOLS" filter -Oz -m+ -s IndelHardFilter -e "$IS_INDEL && ($INDEL_EXPR)" -o "$all"
    "$BCFTOOLS" view -f PASS -i "F_MISSING<=$MAX_MISS" -Oz -o "$rel" "$all"
done < <(grep -v '^#' "$CHRLIST" | awk 'NF>=2 && $1 ~ /^[0-9]+$/')   # autosomes only

for kind in all release; do
    out=$D_FILTER/yunnan234.${kind}.vcf.gz
    [[ -s $out ]] || "$BCFTOOLS" concat --naive -f "$D_FILTER/${kind}.list" -Oz -o "$out"
    "$BCFTOOLS" index -t -f "$out"
    echo "${kind}: $("$BCFTOOLS" index -n "$out") records"
    md5sum "$out" "$out.tbi" >> "$D_FILTER/MD5SUMS"
done

echo "[07] done -> $D_FILTER/yunnan234.{all,release}.vcf.gz"
