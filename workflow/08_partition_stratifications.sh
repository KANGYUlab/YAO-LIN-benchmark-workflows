#!/usr/bin/env bash
# Build Total / GIAB-lifted / YAO-only partitions for hap.py and Truvari strata.
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env stratum_manifest.tsv}
MANIFEST=${2:?Usage: $0 config/config.env stratum_manifest.tsv}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
: "${BENCHMARK_DIR:?}" "${GIAB_LIFTED_BED:?}"

OUT_DIR=${STRATIFICATION_OUT_DIR:-$BENCHMARK_DIR/stratifications}
OUT_TSV=${STRATIFICATION_TSV:-$OUT_DIR/YAO_final_validated_stratifications_split.tsv}

${PYTHON:-python3} "$ROOT/scripts/partition_stratifications.py" \
  --manifest "$MANIFEST" \
  --benchmark "$BENCHMARK_DIR/final/YAO-LIN.benchmark.bed" \
  --giab-lifted "$GIAB_LIFTED_BED" \
  --output-dir "$OUT_DIR" \
  --output-tsv "$OUT_TSV"
echo "Wrote $OUT_TSV"
