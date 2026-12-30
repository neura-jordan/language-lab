#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c MANIFEST.sha256 --quiet
mkdir ref
mv results fast ref/
cp *.csv summary.json ref/
bash build.sh
bash run.sh small
bash series.sh
bash rerank.sh
bash postcheck.sh
for name in lab/pairs counterfactual;do
 g++ -std=c++17 -O3 -march=native "$name.cpp" -o "bin/${name##*/}"
done
bin/pairs >bin/pairs.check
cmp pairs.log bin/pairs.check
bin/counterfactual >bin/ablation.check
cmp ablation.log bin/ablation.check
python3 -B summaries.py
for f in Recovery.csv Shapes.csv Pairs.csv Origins.csv summary.json;do cmp "$f" "ref/$f";done
for t in pilot blind;do cmp results/$t/certificate.log ref/results/$t/certificate.log;done
echo 'Scientific outputs match. Hardware-dependent timings are in Costs.csv.'
sha256sum -c DIGESTS.sha256 --quiet || echo 'Inspect raw differences for compiler, padding or arithmetic variations.'
