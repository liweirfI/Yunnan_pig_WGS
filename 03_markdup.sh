#!/usr/bin/env bash
# 03_markdup.sh -- PCR duplicates (Sambamba markdup); duplicates are not used for variant calling.
# Methods: "Post-alignment Processing and Variant Calling".
# Base quality score recalibration is not applied (see README, "Base quality score recalibration").
source "$(dirname "$0")/00_config.sh"

read_samples | while IFS=$'\t' read -r sample fq_dir r1 r2 breed; do
    rgbam=$D_BAM/${sample}.sort.addRG.bam
    dedup=$D_CLEANBAM/${sample}.dedup.bam
    [[ -s $dedup ]] && continue
    "$SAMBAMBA" markdup -r -t "$THREADS" --tmpdir="$TMP_DIR" \
        --overflow-list-size 1000000 --hash-table-size 1000000 \
        "$rgbam" "$dedup"
done

echo "[03] done -> $D_CLEANBAM/<sample>.dedup.bam"
