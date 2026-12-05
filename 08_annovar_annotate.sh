#!/usr/bin/env bash
# 08_annovar_annotate.sh -- functional annotation of the release set with ANNOVAR against Ensembl release 116.
# Methods: "Variant Filtration and Annotation".  Produces the category counts behind Figure 4.
# ANNOVAR ships no pig database, so a refGene-style database is built from the Ensembl GTF.
source "$(dirname "$0")/00_config.sh"

BUILD=${BUILD:-susScr11}
DB=$D_ANNO/db
REL=$D_FILTER/yunnan234.release.vcf.gz
mkdir -p "$DB"

# ---- one-off: GTF -> GenePred -> ANNOVAR refGene database ----
if [[ ! -s $DB/${BUILD}_refGeneMrna.fa ]]; then
    "$ANNOVAR_GTF2GP" -genePredExt <(zcat -f "$GTF") "$DB/${BUILD}_refGene0.txt"
    nl -ba "$DB/${BUILD}_refGene0.txt" > "$DB/${BUILD}_refGene.txt"
    perl "$(dirname "$TABLE_ANNOVAR")/retrieve_seq_from_fasta.pl" \
        "$DB/${BUILD}_refGene.txt" --seqfile "$REF" --format refGene \
        -out "$DB/${BUILD}_refGeneMrna.fa"
fi

for TYPE in SNP INDEL; do
    vcf=$D_ANNO/release_${TYPE}.vcf.gz
    [[ $TYPE == SNP ]] && sel='strlen(REF)=1 && strlen(ALT)=1' || sel='strlen(REF)>1 || strlen(ALT)>1'
    [[ -s $vcf ]] || "$BCFTOOLS" view -G -i "$sel" -Oz -o "$vcf" "$REL"
    prefix=$D_ANNO/yunnan234_${TYPE}
    [[ -s ${prefix}.${BUILD}_multianno.txt ]] || \
        perl "$TABLE_ANNOVAR" "$vcf" "$DB" \
            -buildver "$BUILD" -out "$prefix" \
            -protocol refGene -operation g \
            -vcfinput -remove -polish -nastring . -thread "$THREADS"
done

# ---- Figure 4: counts and percentages per category; denominator = all SNPs (InDels) of the release set ----
"$PYTHON" - "$D_ANNO" "$BUILD" "$D_STATS/Fig4_annotation_categories.tsv" <<'PY'
import collections, sys, os
anno_dir, build, out = sys.argv[1], sys.argv[2], sys.argv[3]
ORDER = ["exonic", "splicing", "UTR5", "UTR3", "intronic", "upstream", "downstream", "intergenic", "ncRNA", "others"]


def fold(x):
    # ncRNA first ('ncRNA_exonic' contains 'exonic'); 'exonic;splicing' -> splicing; 'upstream;downstream' -> upstream
    x = x.lower()
    for key, cat in (("ncrna", "ncRNA"), ("splicing", "splicing"), ("exonic", "exonic"), ("utr3", "UTR3"),
                     ("utr5", "UTR5"), ("intergenic", "intergenic"), ("intronic", "intronic"),
                     ("upstream", "upstream"), ("downstream", "downstream")):
        if key in x:
            return cat
    return "others"


table = {}
for t in ("SNP", "INDEL"):
    counts = collections.Counter()
    with open(os.path.join(anno_dir, f"yunnan234_{t}.{build}_multianno.txt")) as fh:
        col = fh.readline().rstrip("\n").split("\t").index("Func.refGene")
        for line in fh:
            counts[fold(line.split("\t")[col])] += 1
    table[t] = counts
ts, ti = sum(table["SNP"].values()), sum(table["INDEL"].values())
with open(out, "w") as fh:
    fh.write("Category\tSNP_count\tSNP_percent\tInDel_count\tInDel_percent\n")
    for c in ORDER:
        fh.write(f"{c}\t{table['SNP'][c]}\t{100*table['SNP'][c]/ts:.2f}\t{table['INDEL'][c]}\t{100*table['INDEL'][c]/ti:.2f}\n")
    fh.write(f"total\t{ts}\t100.00\t{ti}\t100.00\n")
print(f"SNP {ts} / InDel {ti} annotated")
PY

echo "[08] done -> $D_STATS/Fig4_annotation_categories.tsv"
