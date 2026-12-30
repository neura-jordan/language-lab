#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
g++ -O3 -march=native -std=c++17 -fopenmp compare.cpp -lgmpxx -lgmp -o compare
g++ -O3 -march=native -std=c++17 descend_record.cpp -lgmpxx -lgmp -o secondary
python3 -B prep.py 6 > plan.log
for i in $(seq 1 900);do
 if grep -q '^done words 30536642251142347 left 1161180496 hits 1820181220$' first.log;then break;fi
 sleep 2
done
grep -q '^done words 30536642251142347 left 1161180496 hits 1820181220$' first.log
./compare save > saved.log
tail -1 saved.log
df -h .
pids=""
for i in 0 1 2 3 4 5;do
 (time ./secondary $(cat job$i) <graph.tmp > bit$i.log) 2>bit$i.time &
 pids="$pids $!"
done
for id in $pids;do wait "$id";done
./compare test > matched.log
tail -1 matched.log
