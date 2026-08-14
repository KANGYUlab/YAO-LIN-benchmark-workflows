#!/usr/bin/env bash
# Project assembly-coordinate masks to the YAO reference and build the exclusion BED.
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
: "${LIN_MAT_MASK:?}" "${LIN_PAT_MASK:?}" "${MAT_PAF:?}" "${PAT_PAF:?}"
: "${MAT_RELIABLE_BED:?}" "${PAT_RELIABLE_BED:?}" "${BENCHMARK_DIR:?}"

mkdir -p "$BENCHMARK_DIR/masks"
MAT_PROJ=$BENCHMARK_DIR/masks/mat.projected.bed
PAT_PROJ=$BENCHMARK_DIR/masks/pat.projected.bed
MAT_KEEP=$BENCHMARK_DIR/masks/mat.projected.in_reliable.bed
PAT_KEEP=$BENCHMARK_DIR/masks/pat.projected.in_reliable.bed
PROJECTED_MASK_BED=${PROJECTED_MASK_BED:-$BENCHMARK_DIR/projected_masks.bed}

${PYTHON:-python3} "$ROOT/scripts/project_bed_via_paf.py" --paf "$MAT_PAF" --bed "$LIN_MAT_MASK" --output "$MAT_PROJ"
${PYTHON:-python3} "$ROOT/scripts/project_bed_via_paf.py" --paf "$PAT_PAF" --bed "$LIN_PAT_MASK" --output "$PAT_PROJ"

# Restrict projected masks to haplotype-specific reliable intervals, then union.
bedtools intersect -a "$MAT_PROJ" -b "$MAT_RELIABLE_BED" | bedtools sort -i - > "$MAT_KEEP"
bedtools intersect -a "$PAT_PROJ" -b "$PAT_RELIABLE_BED" | bedtools sort -i - > "$PAT_KEEP"
cat "$MAT_KEEP" "$PAT_KEEP" | bedtools sort -i - | bedtools merge -i - > "$PROJECTED_MASK_BED"
echo "Wrote $PROJECTED_MASK_BED"
