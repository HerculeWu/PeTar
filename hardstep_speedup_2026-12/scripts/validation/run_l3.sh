#!/usr/bin/env bash
# Validation level 3 (2026-12-06): binary-single scattering ensembles with l3_scatter (build_l3.sh). Settings em05, em2,
# im05, im2; groups A (ORIGINAL), Ap (ORIGINAL, impact parameter x (1 + 1e-13): null group), B (ALL); N scatterings
# per group and setting (default 10000) in chunks of 1250, 4 chunks side by side per tools/run.sh call.
# Workspace root, WITHOUT run.sh around it:  bash PeTar/test/stig/validation/run_l3.sh [N]
# Output: .build/val/l3/<setting>/<grp>.<first>.txt
set -u
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; V="$W/.build/val"; N=${1:-10000}; C=1250
one() {  # setting grp first
  local s=$1 g=$2 f=$3 v p=0
  case $g in A) v=ORIG ;; Ap) v=ORIG; p=1e-13 ;; B) v=ALL ;; esac
  /usr/bin/time -f "$s $g $f %e s" "$V/l3_scatter.$v" $s $f $C $p "$V/l3/$s/$g.$f.txt"
}
export -f one; export V C
jobs=()
for s in em05 em2 im05 im2; do mkdir -p "$V/l3/$s"; for g in A Ap B; do for ((f=0; f<N; f+=C)); do jobs+=("$s $g $f"); done; done; done
for ((k=0; k<${#jobs[@]}; k+=4)); do
  "$W/tools/run.sh" -- bash -c 'for j in "$@"; do one $j & done; wait' _ "${jobs[@]:k:4}" 2>&1 | grep -v "^$"
done
