#!/usr/bin/env bash
# Validation level 4 ensembles (2026-12-06): runs of one set for a range of indices, groups A (ORIGINAL), A' (ORIGINAL
# with r_out = r_out(A) (1 + 1e-13), the null group), B (ALL, same automatic r_out as A). Workspace root, WITHOUT
# run.sh around it; every tools/run.sh call runs J jobs side by side with 4/J threads each (STIG_OMP), each job one
# PeTar run (a run.sh call is capped at 10 min, so J is chosen so that a run fits):
#   bash PeTar/test/stig/validation/ens_run.sh <set> <first> <last> [J]
# A' needs r_out of A ("Mean outer changeover radius" in A's stdout), so the index i runs A_i first, then A'_i and B_i.
# Output: .build/val/ens/<set>/<i>_<A|Ap|B>/ (stdout, stderr, snapshots, time_inner.txt).
set -u
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; E="$W/.build/val/ens"; F="$W/.build/comb/full"
set_=$1; first=$2; last=$3; J=${4:-1}; T=$((4 / J))
case $set_ in
  4d) bin=base; inp=base.input; opt="-u 1 -b 450 -t 2 -o 0.25 -w 1 --detect-interrupt 1" ;;
  4b) bin=off;  inp=pb.input2; opt="-u 0 -b 800 -t 20 -o 1 -w 1" ;;
  4c) bin=off;  inp=imbh.input; opt="-u 0 -b 0 -t 18 -o 2 -w 1" ;;
  *) echo "unknown set"; exit 2 ;;
esac
job() {  # i grp
  local i=$1 g=$2 d="$E/$set_/$1_$2" v ex=""
  case $g in A|Ap) v=ORIG ;; B) v=ALL ;; esac
  if [ $g = Ap ]; then
    local r=$(grep -m1 "Mean outer changeover radius" "$E/$set_/${i}_A/stdout" | awk '{print $NF}')
    ex="-r $(python3 -c "print(repr($r*(1+1e-13)))")"
  fi
  rm -rf "$d"; mkdir -p "$d"; cd "$d"
  echo "$ex" > extra_opt.txt
  OMP_NUM_THREADS=$T OMP_STACKSIZE=128M /usr/bin/time -o time_inner.txt -f "%e" "$F/petar.$v.$bin" $opt $ex "$E/ic/$set_/$i/$inp" > stdout 2> stderr
  echo "$? $(tail -1 time_inner.txt)" > rc.txt
}
export -f job; export E F set_ opt bin inp T
batch() {  # grp indices...
  local g=$1; shift
  echo "$(date +%T) $set_ $g $* cores: $(ps -eLo psr,pcpu,comm --sort=-pcpu | awk '$1<=3' | grep -v ' ps$' | head -2 | tr '\n' ';')" >> "$E/$set_.log"
  STIG_OMP=$T "$W/tools/run.sh" -- bash -c 'for i in "$@"; do job $i '$g' & done; wait' _ "$@"
}
mkdir -p "$E/$set_"
idx=($(seq $first $last))
for ((s=0; s<${#idx[@]}; s+=J)); do
  chunk=("${idx[@]:s:J}")
  for g in A Ap B; do batch $g "${chunk[@]}"; done
  for i in "${chunk[@]}"; do for g in A Ap B; do echo "$set_ $i $g $(cat $E/$set_/${i}_$g/rc.txt 2>/dev/null || echo killed)"; done; done
done
