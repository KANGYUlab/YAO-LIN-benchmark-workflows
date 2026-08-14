#!/usr/bin/env bash
# Combine haplotype-specific telomere, rDNA, base-error and heterogeneity BEDs.
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PYTHON=${PYTHON:-python3}
: "${LIN_MAT_MASK:?}" "${LIN_PAT_MASK:?}"

combine_one() {
  local output=$1
  shift
  local beds=()
  local path
  for path in "$@"; do
    [[ -n "$path" && -s "$path" ]] && beds+=("$path")
  done
  if (( ${#beds[@]} == 0 )); then
    echo "WARNING: no input BEDs for $output" >&2
    : > "$output"
    return
  fi
  local args=()
  for path in "${beds[@]}"; do args+=(--bed "$path"); done
  "$PYTHON" "$ROOT/scripts/combine_beds.py" "${args[@]}" --output "$output"
  echo "Wrote $output"
}

mkdir -p "$(dirname "${LIN_MAT_MASK}")" "$(dirname "${LIN_PAT_MASK}")"
combine_one "$LIN_MAT_MASK" \
  "${TELOMERE_MAT_BED:-}" \
  "${RDNA_MAT_BED:-${RDNA_BED:-}}" \
  "${BASE_ERROR_MAT_BED:-}" \
  "${HETEROGENEOUS_MAT_BED:-${HET_OUT_DIR:-}/final/heterogeneous.regions.bed}"
combine_one "$LIN_PAT_MASK" \
  "${TELOMERE_PAT_BED:-}" \
  "${RDNA_PAT_BED:-${RDNA_BED:-}}" \
  "${BASE_ERROR_PAT_BED:-}" \
  "${HETEROGENEOUS_PAT_BED:-${HET_OUT_DIR:-}/final/heterogeneous.regions.bed}"
