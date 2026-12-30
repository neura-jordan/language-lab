#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bin
for f in measure grade search check;do
  g++ -O3 -march=native -std=c++17 lab/$f.cpp -o bin/$f &
  ids="$! ${ids:-}"
done
for p in $ids;do wait "$p";done
bin/check
