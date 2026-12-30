#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
arms="blank solo permuted aligned"
mkdir -p results
study(){
 local t=$1 n=$2 d="results/$3"
 mkdir -p "$d"
 (cd base; ../bin/measure "$t" "$n" "../$d" 0)
 cat "$d/trace.txt"
 if [ "$t" != 0 ];then
  local ids=""
  for a in $arms;do
    bin/search results/practice "$d" "$a" "$n" 2304 &
    ids="$! $ids"
  done
  for p in $ids;do wait "$p";done
  bin/grade "$t" "$n" "$d" 0
  for a in $arms;do echo "$a";tail -1 "$d/$a.log";done
 fi
}
case "${1:-all}" in
 small) study 0 2304 practice;study 1 6000 pilot;;
 full) study 2 1000000 blind;;
 known) study 3 100000 retention;;
 all) study 0 2304 practice;study 1 6000 pilot;study 2 1000000 blind;study 3 100000 retention;;
esac
