# When a symbolic solver changes its language

Language Lab, 29 December 2026. Working paper 02. This is a self-contained replication kit. All problem generators are now public. Future tests on them are replications, not fresh blinded tests. This archive contains AI-assisted code, synthetic data and the paper. See the final section of the paper for limitations and disclosure.

## Reproduce the results

Use Linux x86-64, Bash, GNU coreutils, GNU C++17 with Boost headers and Python 3 with NumPy. Keep assertions enabled. Extract the ZIP to a fresh directory. Commands start at its root.

* Run `bash quick.sh` first. This checks archived file hashes and design seals, regenerates the six table files from the packed decisions and time logs, tests symbolic identities, and recomputes the count of observationally ambiguous cases. It does not run the searches again.
* Run `bash full.sh` on a fresh copy for the new experiment. Allow several GB of disk space and tens of CPU minutes. It saves the published tables in ref/, creates new measurements, runs the reference searches and optimized replay, independently certifies the pilot and million-case scores, repeats the intervention and compares the results. Timings vary. DIGESTS.sha256 records raw outputs for local comparisons. Raw struct layouts and floating-point decisions can be compiler or hardware dependent. Investigate any difference in the scientific tables.
* Run `bash stream.sh` on a separate fresh copy for the older 1.2 million case reversal in section 2. This longer reproduction is independent of the new blind test. It uses the initialized prior in base/learned.txt and checks reversal/StreamXII.csv.
* To typeset the paper, run XeLaTeX twice on LanguageLimits.tex with the fonts and packages listed in paper.sty. The compiled PDF is included.

## Design and checks

CONTRACT.md describes the three independent design tasks. PROTOCOL.md and BLIND.sha256 record the pre-run specification and implementation. Hashes document local sequencing and integrity only. There is no third-party timestamp or independent preregistration. Each of A, B and C contains a generator, tests and a separate seal. The first three families have related practice observations. The last three had none. One million counts equations with differing contexts, coefficients and noise, not one million independent families.

base/ is the prior solver. In lab/, measure.cpp supplies a common observation transcript. search.cpp and synthesis.hpp generate and rank fallback expressions. grade.cpp and identity.hpp score them. certify.cpp checks ratios by cross multiplication on separate intervals. It reduces fractions for comparison, allowing nonprimitive generator coefficients. pairs.cpp counts a sufficient condition for indistinguishability. The latter two checks and counterfactual.cpp are post-hoc. The faster implementation in accelerate.py is generated from the reference and checked against every prediction by rerank.sh. Logs for both timings are retained, including the two reference overruns. The 500 CPU-second ceiling is per million-case arm, including a fixed historical charge. It does not constrain validation or the computational cost of designing the algorithms.

## Data and file keys

* Recovery.csv has counts, abstentions, errors and exact percentages. Costs.csv contains both implementations. Pairs.csv compares each control to aligned messages on the same tasks. Origins.csv describes the sources of aligned successes. Shapes.csv aggregates by generator law. summary.json has compact counts.
* In every outcomes.gz the decompressed rows have 10 bytes. Byte 0 is the family in order A0, B0, C0, A1, B1, C1, familiar. Byte 1 gives agreement on the non-response context. Bytes 2 through 4 encode exact, fallback and abstain flags respectively. In each byte the bits from low to high correspond to frozen, blank, solo, permuted and aligned. Blank uses no promoted fallback supports. All arms share the original estimator. For aligned successes byte 5 stores the candidate source and bytes 6 through 9 the unsigned little-endian support mask. See lab/synthesis.hpp for the term order. A source of 7+k denotes a dictionary slot. The other routes are defined in the same file.
* bounds.gz has one little-endian uint16 per row. The lower eleven bits index the scalar law within the family, using the enumeration in lab/certify.cpp. Bit 11 marks representability under the audited restrictions. This is a diagnostic upper bound, not an accuracy score.
* The pilot has 6,000 rows, the main study 1,000,000 and the retention control 100,000. The separate 2,304 practice observations have no supplied labels in search. The full runner regenerates all raw measurement and prediction files from seeds. The compact archives include example formulas, dictionaries, per-case flags and timings. Tables for overlapping subsets must not be added.
* ablation.log shows the intervention on zero-based main row 320629. The matching arm solved it alone, yet the same correct support existed in all three learned libraries. The causal evidence concerns ranking, not invention.
