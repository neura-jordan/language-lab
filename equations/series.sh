#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c BLIND.sha256 --quiet
for t in 2 3;do
 if [ "$t" = 2 ];then n=1000000;d=results/blind;else n=100000;d=results/retention;fi
 mkdir -p "$d"
 date -u
 (cd base; time ../bin/measure "$t" "$n" "../$d" 0)
 cat "$d/trace.txt"
 for a in aligned permuted solo blank;do
  time bin/search results/practice "$d" "$a" "$n" 2304
  echo "$a";tail -1 "$d/$a.log";date -u
 done
 bin/grade "$t" "$n" "$d" 0
done
