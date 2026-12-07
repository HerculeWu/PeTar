#!/usr/bin/env bash
# Combined patch (2026-12-05): AR end-time secant (SDAR 9e9697a) + Hermite neighbour force A+B+C(Q)+E (SDAR 585ca30,
# PeTar b0183623). Writes the two patch files and unpacks four source trees into .build/comb (workspace root):
#   bash PeTar/test/stig/combined/mk_trees.sh        (no compiling; the SDAR and PeTar repositories are only read)
# Trees:  sdar_orig  = SDAR 910183f (reproducibility-fix base, before the secant change)
#         sdar_all   = sdar_orig + reports/sdar_all.diff        (= SDAR 585ca30)
#         petar_orig = PeTar bbaf4b1f (reproducibility-fix base: r_min_mass workaround dropped, SDAR f176374 + 910183f)
#         petar_all  = petar_orig + reports/petar_all.diff      (the needed files of b0183623)
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/comb"; R="$W/PeTar/test/stig/combined/reports"
S0=910183f; S1=585ca30; P0=bbaf4b1f; P1=b0183623
# PeTar files the combined version needs (everything else between P0 and P1 is the tidal-tensor option, the
# hard-step timers in hard.hpp / ar_interaction.hpp, configure switches for the tensor, or test files)
PF="src/changeover.hpp src/hermite_interaction.hpp src/hermite_nb.hpp src/hermite_nb_q.hpp src/hermite_nb_soa.hpp src/hard_breakdown_profile.hpp"
mkdir -p "$B" "$R"
git -C "$W/SDAR" diff $S0 $S1 -- src > "$R/sdar_all.diff"
git -C "$W/PeTar" diff $P0 $P1 -- $PF > "$R/petar_all.diff"
for t in sdar_orig sdar_all petar_orig petar_all; do rm -rf "${B:?}/$t"; mkdir -p "$B/$t"; done
git -C "$W/SDAR" archive $S0 | tar -x -C "$B/sdar_orig"
git -C "$W/SDAR" archive $S0 | tar -x -C "$B/sdar_all"
git -C "$W/PeTar" archive $P0 | tar -x -C "$B/petar_orig"
git -C "$W/PeTar" archive $P0 | tar -x -C "$B/petar_all"
(cd "$B/sdar_all" && patch -s -p1 < "$R/sdar_all.diff")
(cd "$B/petar_all" && patch -s -p1 < "$R/petar_all.diff")
# checks: patched trees equal the commits
for f in $(git -C "$W/SDAR" diff --name-only $S0 $S1 -- src); do
  git -C "$W/SDAR" show $S1:$f | cmp -s - "$B/sdar_all/$f" || { echo "MISMATCH SDAR $f"; exit 1; }; done
for f in $PF; do git -C "$W/PeTar" show $P1:$f | cmp -s - "$B/petar_all/$f" || { echo "MISMATCH PeTar $f"; exit 1; }; done
for t in petar_orig petar_all; do cp "$W/.build/tsync/get_version.hpp" "$B/$t/src/get_version.hpp"; done
echo "trees in $B; patched files equal SDAR $S1 / PeTar $P1"
for d in sdar_all petar_all; do
  echo "$d.diff: $(grep -c '^+++ ' "$R/$d.diff") files, $(awk '/^\+\+\+ |^--- /{next} /^\+/{a++} /^-/{d++} END{print "+" a+0 " / -" d+0}' "$R/$d.diff") lines, $(wc -l < "$R/$d.diff") diff lines"
done
