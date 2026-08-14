#!/usr/bin/env bash
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
mkdir -p "$BENCHMARK_DIR/final"

CANDIDATE_VCF=${CANDIDATE_VCF:-$BENCHMARK_DIR/dipcall/LIN.dip.vcf.gz}
: "${YAO_CONTIGS:?}"
${PYTHON:-python3} "$ROOT/scripts/validate_benchmark_vcf.py" \
  --vcf "$CANDIDATE_VCF" --element "$ELEMENT_IVAR" --hifi "$HIFI_IVAR" --ont "$ONT_IVAR" \
  --min-depth 20 --min-fraction 0.20 --output "$BENCHMARK_DIR/final/YAO-LIN.validated.vcf"

${PYTHON:-python3} "$ROOT/scripts/convert_sex_gt_haploid.py" \
  --vcf "$BENCHMARK_DIR/final/YAO-LIN.validated.vcf" \
  --x-nonpar "$X_NONPAR_BED" --y-nonpar "$Y_NONPAR_BED" \
  --output "$BENCHMARK_DIR/final/YAO-LIN.vcf"

${PYTHON:-python3} "$ROOT/scripts/classify_benchmark_vcf.py" \
  --vcf "$BENCHMARK_DIR/final/YAO-LIN.vcf" --output-prefix "$BENCHMARK_DIR/final/YAO-LIN"
${PYTHON:-python3} "$ROOT/scripts/decompose_vcf_biallelic.py" \
  --vcf "$BENCHMARK_DIR/final/YAO-LIN.SV.vcf" \
  --output "$BENCHMARK_DIR/final/YAO-LIN.SV.biallelic.vcf"

cat "$MAT_RELIABLE_BED" "$PAT_RELIABLE_BED" | bedtools sort -i - | bedtools merge -i - \
  | bedtools subtract -a - -b "$PROJECTED_MASK_BED" > "$BENCHMARK_DIR/final/YAO-LIN.benchmark.unfiltered.bed"
${PYTHON:-python3} "$ROOT/scripts/filter_bed_by_contigs.py" \
  --bed "$BENCHMARK_DIR/final/YAO-LIN.benchmark.unfiltered.bed" \
  --contigs "$YAO_CONTIGS" \
  --output "$BENCHMARK_DIR/final/YAO-LIN.benchmark.bed"

for vcf in "$BENCHMARK_DIR/final"/*.vcf; do bgzip -f "$vcf"; tabix -f -p vcf "$vcf.gz"; done
