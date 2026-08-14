#!/usr/bin/env bash
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env input.bam output_dir gene_bed [truth.tsv]}
BAM=${2:?}; OUT=${3:?}; GENES=${4:?}; TRUTH=${5:-}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
mkdir -p "$OUT"
ACCESS="$OUT/YAO.accessible-regions.bed"
cnvkit.py access "$YAO_REF" -o "$ACCESS"
cnvkit.py batch "$BAM" --method wgs --fasta "$YAO_REF" --access "$ACCESS" \
  --annotate "$GENES" --output-dir "$OUT" -n --diagram --scatter
BASE=$(basename "$BAM"); BASE=${BASE%.bam}; BASE=${BASE%.cram}
CNS="$OUT/$BASE.call.cns"
if [[ ! -s "$CNS" ]]; then
  cnvkit.py call "$OUT/$BASE.cns" -o "$CNS"
fi
cnvkit.py genemetrics "$OUT/$BASE.cnr" -s "$CNS" -t 0.2 -m 1 --median \
  -o "$OUT/$BASE.genemetrics.tsv"

if [[ -n "$TRUTH" ]]; then
  ${PYTHON:-python3} "$ROOT/scripts/evaluate_gcnv_direction.py" \
    --truth "$TRUTH" \
    --genemetrics "$OUT/$BASE.genemetrics.tsv" \
    --output "$OUT/$BASE.direction_agreement.tsv"
fi
