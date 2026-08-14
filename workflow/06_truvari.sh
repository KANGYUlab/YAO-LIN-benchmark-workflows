#!/usr/bin/env bash
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env query.vcf.gz region.bed output_dir [truth_sample] [query_sample]}
QUERY=${2:?}; REGION=${3:?}; OUT=${4:?}; TRUTH_SAMPLE=${5:-syndip}; QUERY_SAMPLE=${6:-}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT

${PYTHON:-python3} "$ROOT/scripts/prepare_sv_query.py" --vcf "$QUERY" \
  --contigs "$YAO_CONTIGS" --min-size 50 --output "$TMP/query.vcf"
bgzip -c "$TMP/query.vcf" > "$TMP/query.vcf.gz"
tabix -p vcf "$TMP/query.vcf.gz"

if [[ -z "$QUERY_SAMPLE" ]]; then
  mapfile -t QUERY_SAMPLES < <(bcftools query -l "$TMP/query.vcf.gz")
  if (( ${#QUERY_SAMPLES[@]} != 1 )); then
    echo "Expected exactly one query sample, found ${#QUERY_SAMPLES[@]}" >&2
    exit 2
  fi
  QUERY_SAMPLE=${QUERY_SAMPLES[0]}
fi
: "${QUERY_SAMPLE:?query sample name could not be inferred; pass it explicitly}"

truvari bench -b "$BENCHMARK_DIR/final/YAO-LIN.SV.biallelic.vcf.gz" -c "$TMP/query.vcf.gz" \
  -f "$YAO_REF" -o "$OUT" --includebed "$REGION" --passonly --dup-to-ins \
  -r 500 -p 0.7 -P 0.7 -s 50 -S 50 --sizemax 50000 \
  --bSample "$TRUTH_SAMPLE" --cSample "$QUERY_SAMPLE"

if [[ -s "$OUT/summary.json" ]]; then
  ${PYTHON:-python3} "$ROOT/scripts/extract_truvari_metrics.py" \
    --summary "$OUT/summary.json" \
    --output "$OUT/metrics.tsv"
fi
