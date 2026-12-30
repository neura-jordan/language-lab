#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -B quick.py
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cp -R engine independent collatz "$scratch"/
(
  cd "$scratch/independent"
  python3 -B brute.py >brute.replayed
  cmp brute.out brute.replayed
)
(
  cd "$scratch/engine"
  python3 -B endpoint_check.py >endpoint.new
  cmp endpoint_check.log endpoint.new
  python3 -B search.py >new.log
  python3 -B challenge.py >new.challenge
)
for f in r{2,3,4,5}.csv trials.json challenge.csv;do
  cmp engine/"$f" "$scratch/engine/$f"
done
(
  cd "$scratch/collatz"
  g++ -std=c++17 -Wall -O3 -fopenmp carry.cpp -o carry
  python3 -B checks.py >small.log
  cmp checks.log small.log
  if [ "${1:-}" = "--count" ]; then
    OMP_NUM_THREADS=${OMP_NUM_THREADS:-3} ./carry 178 154 > replay.csv
    cmp full.csv replay.csv
  fi
)
echo 'Requested replication checks passed.'
