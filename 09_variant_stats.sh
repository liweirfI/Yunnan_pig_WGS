#!/usr/bin/env bash
# 09_variant_stats.sh -- Ti/Tv ratio, SNP mutation spectrum and variant density of the release set.
# Technical Validation: Figure 2 (mutation types, Ti/Tv), Figure 3 (SNPs and InDels per window,
# 18 autosomes) and per-chromosome counts.
source "$(dirname "$0")/00_config.sh"

REL=$D_FILTER/yunnan234.release.vcf.gz
WIN=${WIN:-1000000}
for TYPE in SNP INDEL; do
    tsv=$D_STATS/${TYPE}_chrom_pos.tsv
    if [[ $TYPE == SNP ]]; then sel='strlen(REF)=1 && strlen(ALT)=1'; else sel='strlen(REF)>1 || strlen(ALT)>1'; fi
    [[ -s $tsv ]] || "$BCFTOOLS" query -i "$sel" -f '%CHROM\t%POS\t%REF\t%ALT\n' "$REL" > "$tsv"
done

"$PYTHON" - "$D_STATS" "$CHRLIST" "$WIN" <<'PY'
import collections, os, sys
stats_dir, chrlist, win = sys.argv[1], sys.argv[2], int(sys.argv[3])

# ---- Figure 2: six strand-collapsed mutation classes + Ti/Tv ----
comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
spectrum = collections.Counter()
snp_per_chr = collections.Counter()
bins = collections.Counter()
with open(os.path.join(stats_dir, "SNP_chrom_pos.tsv")) as fh:
    for line in fh:
        chrom, pos, ref, alt = line.rstrip("\n").split("\t")
        snp_per_chr[chrom] += 1
        bins[(chrom, (int(pos) - 1) // win, 0)] += 1
        if ref in comp and alt in comp:
            if ref in ("A", "G"):          # collapse to a pyrimidine-first reference
                ref, alt = comp[ref], comp[alt]
            spectrum[f"{ref}>{alt}"] += 1
ti = spectrum["C>T"] + spectrum["T>C"]
tv = sum(v for k, v in spectrum.items() if k not in ("C>T", "T>C"))
total = sum(spectrum.values())
if not total:
    sys.exit("no SNP records found - did step 07 run?")
titv = f"{ti/tv:.4f}" if tv else "NA"
with open(os.path.join(stats_dir, "Fig2_mutation_spectrum.tsv"), "w") as fh:
    fh.write("Mutation\tCount\tPercent\n")
    for k, v in sorted(spectrum.items(), key=lambda x: -x[1]):
        fh.write(f"{k}\t{v}\t{100*v/total:.2f}\n")
    fh.write(f"Ti/Tv\t{titv}\t\n")
print(f"SNPs {total} | Ti {ti} | Tv {tv} | Ti/Tv {titv}")

indel_per_chr = collections.Counter()
with open(os.path.join(stats_dir, "INDEL_chrom_pos.tsv")) as fh:
    for line in fh:
        chrom, pos = line.split("\t", 2)[:2]
        indel_per_chr[chrom] += 1
        bins[(chrom, (int(pos) - 1) // win, 1)] += 1
sizes, order = {}, []
for line in open(chrlist):
    f = line.split()
    if len(f) >= 2 and not line.startswith("#") and f[0].isdigit():   # autosomes
        sizes[f[0]] = int(f[1]); order.append(f[0])

# ---- per-chromosome counts and density ----
with open(os.path.join(stats_dir, "per_chromosome_density.tsv"), "w") as fh:
    fh.write("Chromosome\tSize (Mb)\tSNP number\tSNP density (bp/SNP)\t"
        "InDel number\tInDel density (bp/InDel)\n")
    for c in order:
        n_s, n_i, L = snp_per_chr[c], indel_per_chr[c], sizes[c]
        d_s = f"{L/n_s:.1f}" if n_s else "NA"
        d_i = f"{L/n_i:.1f}" if n_i else "NA"
        fh.write(f"{c}\t{L/1e6:.2f}\t{n_s}\t{d_s}\t{n_i}\t{d_i}\n")

# ---- Figure 3: variants per window (0-based half-open, last window ends at the chromosome end) ----
with open(os.path.join(stats_dir, "Fig3_window_counts.tsv"), "w") as fh:
    fh.write("chrom\tstart\tend\tSNP\tInDel\n")
    for c in order:
        for b in range((sizes[c] - 1) // win + 1):
            fh.write(f"{c}\t{b*win}\t{min((b+1)*win, sizes[c])}\t{bins[(c, b, 0)]}\t{bins[(c, b, 1)]}\n")
print("wrote Fig2_mutation_spectrum.tsv, per_chromosome_density.tsv and Fig3_window_counts.tsv")
PY

echo "[09] done -> $D_STATS/"
