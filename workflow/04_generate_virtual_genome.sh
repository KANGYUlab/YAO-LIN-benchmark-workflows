#!/usr/bin/env bash
set -euo pipefail

VCF=${1:?Usage: $0 input.vcf.gz reference.fa small|sv output.fa contig1,contig2,...}
REFERENCE=${2:?}
MODE=${3:?}
OUTPUT=${4:?}
CONTIGS=${5:?A comma-separated contig list is required}
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT

${PYTHON:-python3} "$ROOT/scripts/prepare_consensus_vcfs.py" --vcf "$VCF" --mode "$MODE" \
  --hap1 "$TMP/hap1.vcf" --hap2 "$TMP/hap2.vcf" --contigs "$CONTIGS"
for hap in hap1 hap2; do
  bgzip -c "$TMP/$hap.vcf" > "$TMP/$hap.vcf.gz"; tabix -p vcf "$TMP/$hap.vcf.gz"
done

# Each haplotype is generated once from the original backbone. bcftools handles
# overlapping records in coordinate order; no chained consensus is performed.
# Processing is per contig so a REF mismatch falls back only for that contig,
# matching the Supplementary Methods virtual-genome procedure.
samtools faidx "$REFERENCE"
: > "$TMP/hap1.fa"; : > "$TMP/hap2.fa"
IFS=',' read -r -a contig_array <<< "$CONTIGS"
index=0
for chrom in "${contig_array[@]}"; do
  index=$((index + 1))
  ref_contig="$TMP/ref.$index.fa"
  samtools faidx "$REFERENCE" "$chrom" > "$ref_contig"
  samtools faidx "$ref_contig"
  for hap in hap1 hap2; do
    bcftools view -r "$chrom" "$TMP/$hap.vcf.gz" -Oz -o "$TMP/$hap.$index.vcf.gz"
    tabix -p vcf "$TMP/$hap.$index.vcf.gz"
    raw="$TMP/$hap.$index.raw.fa"
    if ! bcftools consensus -H A -f "$ref_contig" "$TMP/$hap.$index.vcf.gz" > "$raw"; then
      # Keep the unedited reference contig when consensus fails for this contig.
      cp "$ref_contig" "$raw"
    fi
    if [[ "$hap" == hap1 ]]; then
      awk '/^>/{sub(/ .*/,""); if ($0 !~ /_hap1$/) $0=$0 "_hap1"} {print}' "$raw" >> "$TMP/hap1.fa"
    else
      awk '/^>/{sub(/ .*/,""); if ($0 ~ /_hap1$/) sub(/_hap1$/,"_hap2"); else if ($0 !~ /_hap2$/) $0=$0 "_hap2"} {print}' "$raw" >> "$TMP/hap2.fa"
    fi
  done
done
cat "$TMP/hap1.fa" "$TMP/hap2.fa" > "$OUTPUT"
