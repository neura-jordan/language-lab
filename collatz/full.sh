#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
bash rerun.sh
cd replay
g++ -std=c++17 -O3 -march=native -fopenmp replay.cpp -o replay
./replay ../review/work 0 744 5 >new.log
cmp new.log replay.log
python3 -B verify.py ../review new.log
