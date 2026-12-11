#!/usr/bin/env bash
# Rename epithelial DEG files to the new cluster names.
# Dry run by default: prints the mv commands. Run with --apply to rename.
set -euo pipefail

base=/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/DEG/pristine_disease/epithelial_specific

declare -A map=(
  ["Glandular-1"]="Glandular"
  ["EMT-epithelia-1"]="Glandular_ECM_high"
  ["Glandular-2"]="Luminal"
  ["EMT-epithelia-2"]="Glandular_Proliferative"
  ["Ciliated-epithelia"]="Ciliated"
  ["Glandular-3"]="PreGlandular"
  ["Glandular-4"]="Glandular_Secretory"
  ["Progenitor-MUC5B+TFF3+"]="MUC5B+"
)

run=echo
[[ "${1:-}" == "--apply" ]] && run=
  
for phase in secretory proliferative; do
  for old in "${!map[@]}"; do
    src="$base/$phase/${old}_${phase}_DEG.RDS"
    dst="$base/$phase/${map[$old]}_${phase}_DEG.RDS"
    [[ -e "$src" ]] && $run mv -n -- "$src" "$dst"
  done
done