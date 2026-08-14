#!/usr/bin/env bash
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env}
source "$CONFIG"
: "${YAO_REF:?}" "${LIN_MAT:?}" "${LIN_PAT:?}" "${LIN_MAT_MASK:?}" "${LIN_PAT_MASK:?}" "${BENCHMARK_DIR:?}"
DIPCALL_RUN=${DIPCALL_RUN:-run-dipcall}

mkdir -p "$BENCHMARK_DIR/masked" "$BENCHMARK_DIR/dipcall"
bedtools maskfasta -fi "$LIN_MAT" -bed "$LIN_MAT_MASK" -fo "$BENCHMARK_DIR/masked/LIN.mat.masked.fa"
bedtools maskfasta -fi "$LIN_PAT" -bed "$LIN_PAT_MASK" -fo "$BENCHMARK_DIR/masked/LIN.pat.masked.fa"

# dipcall 0.3 default configuration; the maintained dipcall wrapper determines
# exact output filenames. Preserve the generated PAFs and reliable BED files.
"$DIPCALL_RUN" "$BENCHMARK_DIR/dipcall/LIN" "$YAO_REF" \
  "$BENCHMARK_DIR/masked/LIN.pat.masked.fa" \
  "$BENCHMARK_DIR/masked/LIN.mat.masked.fa" > "$BENCHMARK_DIR/dipcall/run.sh"
bash "$BENCHMARK_DIR/dipcall/run.sh"
