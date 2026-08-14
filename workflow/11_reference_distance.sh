#!/usr/bin/env bash
# Reference-distance and Het/Hom genotype-composition analysis.
#
# Implements the Supplementary Methods section "Autosomal 31-mer relationships
# and reference distance" (the reference-distance panel of Fig. 2):
#   [1] Mash v2.3 MinHash sketches -> pairwise distance matrix (for the tree)
#   [2] canonical 31-mer presence/absence sets -> Jaccard -> Mash distance
#   [3] Het/Hom genotype-composition ratio from each dipcall callset
#
# Heavy k-mer counting is delegated to mash/meryl (commands recorded below);
# the two custom Python scripts perform the novel exact-k-mer distance and
# Het/Hom steps and are covered by the synthetic regression tests.
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PYTHON=${PYTHON:-python3}
: "${REFDIST_OUT_DIR:?}"

mkdir -p "$REFDIST_OUT_DIR"/{mash,meryl,hethom}

# --- [1] Mash MinHash distance matrix --------------------------------------
# External step (Methods commands):
#   mash sketch -k 31 -s 100000 -o autosomal *.fasta
#   mash triangle autosomal.msh > mash_distance_matrix.txt
# The reported relationship plot was generated from the Mash distance matrix;
# PanTro3 is the outgroup, and its long branch is truncated for visualization.
cat > "$REFDIST_OUT_DIR/mash/README.txt" <<'EOF'
Provide REFDIST_AUTOSOMAL_FASTAS in config.env: one autosomal FASTA per genome,
haplotypes kept separate, restricted to chromosomes 1-22. Methods commands:
  mash sketch -k 31 -s 100000 -o autosomal <autosomal FASTA files>
  mash triangle autosomal.msh > mash_distance_matrix.txt
The reported relationship plot is generated from this distance matrix. PanTro3
(NHGRI_mPanTro3-v2.1_pri) is the outgroup; its long branch is truncated
graphically and does not alter the human pairwise distances.
EOF

# --- [2] canonical 31-mer presence/absence -> Jaccard -> Mash distance ------
if [[ -n "${REFDIST_KMER_TSV:-}" && -s "$REFDIST_KMER_TSV" ]]; then
  "$PYTHON" "$ROOT/scripts/jaccard_mash_distance.py" \
    --input "$REFDIST_KMER_TSV" --k 31 \
    --output "$REFDIST_OUT_DIR/meryl/jaccard_mash_distance.tsv"
  echo "Wrote $REFDIST_OUT_DIR/meryl/jaccard_mash_distance.tsv"
else
  cat > "$REFDIST_OUT_DIR/meryl/README.txt" <<'EOF'
Build the canonical-31mer presence/absence TSV (set_id<TAB>kmer) and point
REFDIST_KMER_TSV at it. Methods: count distinct canonical 31-mers on chr1-22,
reduce to presence/absence (no multiplicity), and combine maternal+paternal by
set union into a diploid LIN query set (the two HG002 haplotypes likewise):
  meryl count k=31 output genome_31.meryl genome.fa
  meryl greater-than 0 genome_31.meryl output genome_31_present.meryl
  meryl print genome_31_present.meryl | awk '{print id"\t"$1}' > id.31mers.tsv
  cat mat.31mers.tsv pat.31mers.tsv | sort -u > LIN_diploid.31mers.tsv
  cat GRCh38.31mers.tsv CHM13.31mers.tsv YAO.31mers.tsv \
      LIN_diploid.31mers.tsv HG002_diploid.31mers.tsv > canonical_31mers.tsv
EOF
  echo "WARNING: REFDIST_KMER_TSV unset; wrote meryl README" >&2
fi

# --- [3] Het/Hom genotype-composition ratio per reference -------------------
if [[ -n "${REFDIST_HETHOM_VCFS:-}" ]]; then
  for pair in $REFDIST_HETHOM_VCFS; do
    label=${pair%%:*}
    vcf=${pair#*:}
    [[ -n "$label" && -n "$vcf" ]] || continue
    "$PYTHON" "$ROOT/scripts/het_hom_ratio.py" --vcf "$vcf" \
      --output "$REFDIST_OUT_DIR/hethom/$label.hethom.tsv"
  done
  echo "Wrote Het/Hom tables under $REFDIST_OUT_DIR/hethom/"
else
  cat > "$REFDIST_OUT_DIR/hethom/README.txt" <<'EOF'
Provide REFDIST_HETHOM_VCFS in config.env as a whitespace-separated list of
label:path pairs, e.g.:
  GRCh38:/path/to/dipcall.GRCh38.vcf.gz
  CHM13:/path/to/dipcall.CHM13.vcf.gz
  YAO:/path/to/dipcall.YAO.vcf.gz
Each VCF is a single-sample dipcall callset; het = 1|0 or 0|1, hom = 1|1, and
1|2 / 2|1 records are excluded from the ratio.
EOF
  echo "WARNING: REFDIST_HETHOM_VCFS unset; wrote het/hom README" >&2
fi
