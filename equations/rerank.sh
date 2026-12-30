#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c BLIND.sha256 --quiet
python3 -B accelerate.py
g++ -O3 -march=native -std=c++17 fast/search.cpp -o bin/efficient
for arg in "pilot 6000" "blind 1000000";do
 read -r set n <<< "$arg"
 d="results/$set"
 for a in permuted aligned blank solo;do
  mkdir -p fast/$set
  test -e fast/$set/samples || ln -s "../../$d/samples" fast/$set/samples
  date -u
  bin/efficient results/practice "fast/$set" "$a" "$n" 2304
  echo "$set $a";tail -1 fast/$set/$a.log
  if [ -s "$d/$a.log" ];then
   cmp fast/$set/$a.bin "$d/$a.bin"
   cmp fast/$set/$a.tsv "$d/$a.tsv"
   diff <(head -n -1 fast/$set/$a.log) <(head -n -1 "$d/$a.log")
   echo identical
  fi
 done
done
