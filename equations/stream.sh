#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/reversal"
cp StreamXII.csv StreamXII.saved
cp ../base/learned.txt .
g++ -std=c++17 -I../base -O3 -march=native -ffp-contract=off stream.cpp -o online
./online >stream/online.log
python3 -B online_check.py
cmp StreamXII.saved StreamXII.csv
echo 'Reversal counts match.'
