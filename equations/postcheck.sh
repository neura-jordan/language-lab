#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bin
g++ -std=c++17 -O3 -march=native lab/certify.cpp -o bin/certify
for w in A B C;do
 g++ -std=c++17 -O2 "$w/check.cpp" -o "bin/check$w"; "bin/check$w"
done
bin/certify results/pilot 1 >results/pilot/certificate.log
bin/certify results/blind 2 >results/blind/certificate.log
