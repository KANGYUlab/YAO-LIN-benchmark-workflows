#!/usr/bin/env bash
# Identify cellular-heterogeneity regions/variants for T2T-LIN mask construction.
#
# Implements the three complementary Approaches in the manuscript Methods, then
# merges them and excludes rDNA arrays. IGV manual review is intentionally left
# as an operator step: supply already-validated SV calls for Approach 1.
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PYTHON=${PYTHON:-python3}

: "${HET_OUT_DIR:?}"
: "${LIN_DIPLOID_FAI:?}"
: "${RDNA_BED:?}"
: "${HET_ONT_SMALL_VCF:?}"

mkdir -p "$HET_OUT_DIR"/{approach1,approach2,approach3,final}

echo "[Approach 1] Structural heterogeneous variants (Sniffles2 + IGV-validated input)"
# Expected production command (run upstream; not re-executed here by default):
#   sniffles --input "$LIN_ONT_DIPLOID_BAM" --reference "$LIN_DIPLOID_FASTA" \
#            --vcf "$HET_OUT_DIR/approach1/sniffles.raw.vcf.gz"
# Then manually review candidates in IGV and write the validated set to
# HET_VALIDATED_SV_VCF (13 candidates were reviewed in the manuscript).
if [[ -n "${HET_VALIDATED_SV_VCF:-}" ]]; then
  "$PYTHON" "$ROOT/scripts/vcf_sites_to_bed.py" \
    --vcf "$HET_VALIDATED_SV_VCF" \
    --output "$HET_OUT_DIR/approach1/validated_sv.bed"
else
  : > "$HET_OUT_DIR/approach1/validated_sv.bed"
  echo "WARNING: HET_VALIDATED_SV_VCF unset; Approach 1 BED left empty" >&2
fi

echo "[Approach 2] 10-kb windows with PASS small-variant count > mean + 2 SD"
"$PYTHON" "$ROOT/scripts/scan_heterogeneity_windows.py" \
  --vcf "$HET_ONT_SMALL_VCF" \
  --fai "$LIN_DIPLOID_FAI" \
  --window "${HET_WINDOW_BP:-10000}" \
  --sd-multiplier "${HET_SD_MULTIPLIER:-2.0}" \
  --all-windows "$HET_OUT_DIR/approach2/window_counts.tsv" \
  --output-bed "$HET_OUT_DIR/approach2/candidate_windows.bed"
echo "NOTE: Inspect Approach 2 windows in IGV before treating them as final masks." >&2

echo "[Approach 3] Three-platform DeepVariant sites with PASS/GQ/VAF/DP filters"
FILTER_EXPR="FILTER='PASS' && FORMAT/GQ > 10 && FORMAT/VAF > 0.2 && FORMAT/VAF < 0.9 && FORMAT/DP > 10"
: > "$HET_OUT_DIR/approach3/merged_sites.bed"
for label_path in \
  "Element:${HET_ELEMENT_SMALL_VCF:-}" \
  "HiFi:${HET_HIFI_SMALL_VCF:-}" \
  "ONT:${HET_ONT_SMALL_VCF}"
do
  label=${label_path%%:*}
  vcf=${label_path#*:}
  if [[ -z "$vcf" ]]; then
    echo "WARNING: missing $label VCF for Approach 3" >&2
    continue
  fi
  filtered="$HET_OUT_DIR/approach3/${label}.filtered.vcf.gz"
  bed="$HET_OUT_DIR/approach3/${label}.filtered.bed"
  bcftools filter -i "$FILTER_EXPR" "$vcf" -Oz -o "$filtered"
  tabix -f -p vcf "$filtered"
  "$PYTHON" "$ROOT/scripts/vcf_sites_to_bed.py" --vcf "$filtered" --output "$bed"
  cat "$bed" >> "$HET_OUT_DIR/approach3/merged_sites.bed"
done
bedtools sort -i "$HET_OUT_DIR/approach3/merged_sites.bed" \
  | bedtools merge -i - > "$HET_OUT_DIR/approach3/merged_sites.merged.bed"

echo "[Final] Merge Approaches 1–3 and exclude rDNA arrays"
cat \
  "$HET_OUT_DIR/approach1/validated_sv.bed" \
  "$HET_OUT_DIR/approach2/candidate_windows.bed" \
  "$HET_OUT_DIR/approach3/merged_sites.merged.bed" \
  | bedtools sort -i - \
  | bedtools merge -i - > "$HET_OUT_DIR/final/heterogeneous.with_rdna.bed"

bedtools subtract -a "$HET_OUT_DIR/final/heterogeneous.with_rdna.bed" -b "$RDNA_BED" \
  > "$HET_OUT_DIR/final/heterogeneous.regions.bed"

echo "Wrote $HET_OUT_DIR/final/heterogeneous.regions.bed"
echo "Combine this BED with telomere, rDNA and base-error masks to build LIN_MAT_MASK / LIN_PAT_MASK."
