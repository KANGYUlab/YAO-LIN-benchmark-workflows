#!/usr/bin/env bash
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env query.vcf.gz output_prefix stratifications.tsv}
QUERY=${2:?}; OUT=${3:?}; STRAT=${4:?}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT

${PYTHON:-python3} "$ROOT/scripts/prepare_small_variant_query.py" --vcf "$QUERY" \
  --x-nonpar "$X_NONPAR_BED" --y-nonpar "$Y_NONPAR_BED" --contigs "$YAO_CONTIGS" \
  --output "$TMP/query.vcf"
bgzip -c "$TMP/query.vcf" > "$TMP/query.vcf.gz"
tabix -p vcf "$TMP/query.vcf.gz"

hap.py "$BENCHMARK_DIR/final/YAO-LIN.SMVR.vcf.gz" "$TMP/query.vcf.gz" \
  -r "$YAO_REF" -o "$OUT" -l "$YAO_CONTIGS" \
  -f "$BENCHMARK_DIR/final/YAO-LIN.benchmark.bed" \
  --pass-only --usefiltered-truth --gender male --engine vcfeval \
  --engine-vcfeval-path "$RTG_PATH" --engine-vcfeval-template "$RTG_TEMPLATE" \
  --stratification "$STRAT" --threads "$THREADS"

if [[ -s "${OUT}.extended.csv" ]]; then
  ${PYTHON:-python3} "$ROOT/scripts/extract_happy_metrics.py" \
    --extended-csv "${OUT}.extended.csv" \
    --output "${OUT}.metrics.tsv"
fi
