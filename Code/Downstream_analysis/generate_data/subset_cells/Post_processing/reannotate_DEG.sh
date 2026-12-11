#!/usr/bin/env bash
# Rename stromal DEG files to the new cluster names.
# Dry run by default: prints the mv commands. Run with --apply to rename.
set -euo pipefail

base=/krummellab/data1/immunox/XREP1a/10x/merged_XREP/Fix2025/DEG/pristine_disease/stromal_specific

declare -A map=(
  ["Activated-fibroblast"]="dStromal_mid"
  ["IGF1+-fibroblast"]="dStromal_early"
  ["HSP-stromal-fibroblast"]="dStromal_late"
  ["SFRP4+-stromal-fibroblast"]="eStromal"
  ["MMP+-fibroblast"]="eStromal_MMPs"
  ["Proliferative-fibroblast"]="eStromal_Cycling"
  ["vascular-smooth-muscle"]="Pericyte"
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