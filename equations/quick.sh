#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
for f in MANIFEST BLIND original freeze-design; do sha256sum -c "$f.sha256" --quiet; done
for w in A B C; do (cd "$w" && sha256sum -c seal.sha256 --quiet); done
python3 -B summaries.py --quick
mkdir -p bin
for tool in check pairs;do g++ -std=c++17 -O3 -march=native "lab/$tool.cpp" -o "bin/$tool";done
bin/check
bin/pairs >bin/pairs.check
cmp bin/pairs.check pairs.log
sha256sum -c MANIFEST.sha256 --quiet
echo 'All tables, the identification count and file checks passed.'
