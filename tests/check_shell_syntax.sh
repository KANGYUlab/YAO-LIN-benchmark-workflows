#!/usr/bin/env bash
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
status=0
for directory in "$ROOT/workflow" "$ROOT/tests"; do
  while IFS= read -r -d '' script; do
    if ! bash -n "$script"; then
      status=1
    fi
  done < <(find "$directory" -type f -name '*.sh' -print0)
done
exit "$status"
