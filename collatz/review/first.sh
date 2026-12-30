#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir work
python3 -B instrument.py
g++ -O3 -march=native -fopenmp -std=c++17 independent_record.cpp -lgmpxx -lgmp -o first
./first > first.log
