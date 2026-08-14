#!/usr/bin/env bash
# Build the all3 small-variant callset: union of PASS sites with HiFi > ONT > Element GT priority.
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PYTHON=${PYTHON:-python3}

: "${ALL3_ELEMENT_VCF:?}" "${ALL3_HIFI_VCF:?}" "${ALL3_ONT_VCF:?}"
OUT_DIR=${ALL3_OUT_DIR:-$RESULTS/all3}
mkdir -p "$OUT_DIR"

rename_sample() {
  local input=$1 sample=$2 output=$3
  printf '%s\n' "$sample" > "$OUT_DIR/${sample}.sample.txt"
  bcftools reheader -s "$OUT_DIR/${sample}.sample.txt" "$input" | bcftools view -Oz -o "$output"
  tabix -f -p vcf "$output"
}

rename_sample "$ALL3_ELEMENT_VCF" Element "$OUT_DIR/Element.vcf.gz"
rename_sample "$ALL3_HIFI_VCF" HiFi "$OUT_DIR/HiFi.vcf.gz"
rename_sample "$ALL3_ONT_VCF" ONT "$OUT_DIR/ONT.vcf.gz"

bcftools merge -m none \
  "$OUT_DIR/HiFi.vcf.gz" "$OUT_DIR/ONT.vcf.gz" "$OUT_DIR/Element.vcf.gz" \
  -Oz -o "$OUT_DIR/merged.none.vcf.gz"
tabix -f -p vcf "$OUT_DIR/merged.none.vcf.gz"

"$PYTHON" "$ROOT/scripts/merge_all3_priority.py" \
  --vcf "$OUT_DIR/merged.none.vcf.gz" \
  --priority HiFi,ONT,Element \
  --sample-name "${SAMPLE:-LIN}" \
  --output "$OUT_DIR/all3.vcf"
bgzip -f "$OUT_DIR/all3.vcf"
tabix -f -p vcf "$OUT_DIR/all3.vcf.gz"
echo "Wrote $OUT_DIR/all3.vcf.gz"
