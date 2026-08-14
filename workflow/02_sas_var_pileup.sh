#!/usr/bin/env bash
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env Element|HiFi|ONT}
PLATFORM=${2:?Usage: $0 config/config.env Element|HiFi|ONT}
source "$CONFIG"

case "$PLATFORM" in
  Element) BAM=$ELEMENT_BAM ;;
  HiFi) BAM=$HIFI_BAM ;;
  ONT) BAM=$ONT_BAM ;;
  *) echo "Unknown platform: $PLATFORM" >&2; exit 2 ;;
esac

CANDIDATE_VCF=${CANDIDATE_VCF:-$BENCHMARK_DIR/dipcall/LIN.dip.vcf.gz}
OUT=$PILEUP_DIR/$PLATFORM
rm -rf "$OUT/intervals"
mkdir -p "$OUT/intervals"

# Anchor positions are merged within 1 kb for efficient regional processing;
# -l keeps pileup output restricted to the original candidate positions.
bcftools query -f '%CHROM\t%POS0\t%POS\n' "$CANDIDATE_VCF" \
  | bedtools sort -i - \
  | bedtools merge -d 1000 -i - > "$OUT/merged.bed"

: > "$OUT/all.tsv"
while IFS=$'\t' read -r chrom start end; do
  region="${chrom}:$((start + 1))-${end}"
  sites="$OUT/intervals/${chrom}_${start}_${end}.bed"
  bcftools query -r "$region" -f '%CHROM\t%POS0\t%POS\n' "$CANDIDATE_VCF" \
    | sort -k1,1 -k2,2n -u > "$sites"
  samtools mpileup -A -B -d 0 -Q 0 --ff 0 -x \
    -f "$YAO_REF" -r "$region" -l "$sites" "$BAM" \
    | ivar variants -q 0 -t 0 -p "$OUT/intervals/${chrom}_${start}_${end}"
done < "$OUT/merged.bed"

# iVar writes one TSV per interval. Retain a single header in the combined file.
mapfile -t ivar_tables < <(find "$OUT/intervals" -maxdepth 1 -name '*.tsv' -type f | sort)
if (( ${#ivar_tables[@]} == 0 )); then
  echo "No iVar TSV files were generated for $PLATFORM" >&2
  exit 1
fi
awk 'FNR==1 && NR!=1 {next} {print}' "${ivar_tables[@]}" > "$OUT/all.tsv"
