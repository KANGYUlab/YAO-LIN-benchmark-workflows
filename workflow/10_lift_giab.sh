#!/usr/bin/env bash
# Project HG002 GIAB v4.2.1 confident regions from GRCh38 to T2T-YAO and
# intersect with the YAO-LIN benchmark BED.
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PYTHON=${PYTHON:-python3}

: "${YAO_REF:?}" "${GIAB_GRCH38_BED:?}"
: "${BENCHMARK_DIR:?}"
OUT_DIR=${GIAB_LIFT_DIR:-$BENCHMARK_DIR/giab_lift}
mkdir -p "$OUT_DIR"

LIFTED_RAW=${GIAB_LIFTED_RAW:-}
if [[ -z "$LIFTED_RAW" ]]; then
  : "${GRCH38_FASTA:?set GRCH38_FASTA or GIAB_LIFTED_RAW}"
  PAF=${GIAB_PAF:-$OUT_DIR/GRCh38_to_YAO.paf}
  CHAIN=${GIAB_CHAIN:-$OUT_DIR/GRCh38_to_YAO.chain}
  if [[ ! -s "$PAF" ]]; then
    minimap2 -cx asm5 --cs "$YAO_REF" "$GRCH38_FASTA" > "$PAF"
  fi
  if [[ ! -s "$CHAIN" ]]; then
    transanno minimap2chain --output "$CHAIN" "$PAF"
  fi
  LIFTED_RAW=$OUT_DIR/GIAB_v4.2.1_lifted_raw.bed
  FAILED=$OUT_DIR/GIAB_v4.2.1_lifted_failed.bed
  # Unique valid targets are written to --output; no-map / multi-map go to --failed.
  transanno liftbed --chain "$CHAIN" --input "$GIAB_GRCH38_BED" \
    --output "$LIFTED_RAW" --failed "$FAILED"
fi

bedtools sort -i "$LIFTED_RAW" | bedtools merge -i - > "$OUT_DIR/GIAB_v4.2.1_lifted_merged.bed"
"$PYTHON" "$ROOT/scripts/finalize_giab_partitions.py" \
  --lifted "$OUT_DIR/GIAB_v4.2.1_lifted_merged.bed" \
  --benchmark "$BENCHMARK_DIR/final/YAO-LIN.benchmark.bed" \
  --output-dir "$OUT_DIR"
echo "Set GIAB_LIFTED_BED=$OUT_DIR/GIAB_v4.2.1_lifted_to_YAO.intersect_benchmark.bed"
