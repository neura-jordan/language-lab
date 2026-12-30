#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
sha256sum -c MANIFEST.sha256 --quiet
python3 spot.py
(cd prior/starts && python3 verify.py)
(
 cd review
 cmp independent.cpp ../prior/independent/independent.cpp
 cmp descend.cpp ../prior/starts/descend.cpp
 cmp prep.py ../prior/starts/prep.py
 cmp bins.csv ../prior/starts/bins.csv
 python3 instrument.py
 python3 audit.py | diff -u reconciled.log -
 g++ -std=c++17 -O2 codec_test.cpp -lgmpxx -lgmp -o codec_test
 python3 check_codec.py | diff -u codec.log -
 g++ -std=c++17 -O3 -march=native lift.cpp -o lift
 python3 lift.py 10 1 1 188 | diff -u root188.log -
 python3 weighted.py | diff -u univariate.log -
)
(cd attack_inference && python3 check_inference.py && python3 check_lift.py --full ../review)
(cd attack_exact && python3 falsify.py ../review | diff -u falsify.log -)
(cd attack_filter && python3 test_filter.py)
sha256sum -c MANIFEST.sha256 --quiet
python3 replay/verify.py review replay/replay.log
echo 'All short audits passed. The full comparison requires the long run.'
