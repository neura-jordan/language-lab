# A sharp first-event bound for the shortcut Collatz map below 2^154

Language Lab, computational working paper 01, version 1.0, 29 December 2026. Unreviewed. Start with FirstEvent.pdf. The paper is typeset with XeLaTeX using the supplied paper.sty and replay-note.tex. Run xelatex FirstEvent.tex twice on a conventional TeX Live installation. No network services are used by the computations.

The finite result under review concerns first descent below the initial integer or a visit to residue 7 modulo 8. The shortcut map halves even inputs and maps odd inputs x to (3x+1)/2. These programs do not establish the Collatz conjecture or the global residue conjecture. No claim of priority, outside validation, peer review or prize eligibility is made.

## Reproduction

Use two fresh, writable extractions with 64-bit little-endian Linux, Bash, GNU coreutils, g++ with C++17 and OpenMP, GMP/GMPXX and Python 3.12. Compile with assertions enabled. Do not pass -DNDEBUG to a compiler or -O to Python. The reference searches use assertions for operations with side effects. Use a regular local filesystem supporting atomic append. Run each path from the root of its own extraction.

- bash quick.sh checks the manifest, short arithmetic, the two older grouped tables, filter stress tests, selected trajectories, encoder, comparator perturbations and recorded logs, then recomputes the two 188-level cycle recurrences. The replay summary check compares the stored replay output with the original histogram. Compilers can take several minutes. This route does not regenerate the large streams.
- bash full.sh checks the manifest, regenerates the two principal enumerations, compares every sorted record, runs the independent decoder and compares its output. Temporary data can exceed 15 GB. Allow at least 18 GB free disk, 8 GB RAM and several hours on a shared host. Work in a clean extraction and retain the output if auditing. Do not run this on top of an interrupted attempt. Timing fields need not match.
- python3 -B spot.py is the smallest starting point. It uses only Python integers to check the sharp witness, the single-prefix obstruction for short starts, and the parity-word count. It cannot prove the upper bound alone.

## Map of the evidence

- review/independent_record.cpp uses the x+1 identity and sorted suffix lists. review/descend_record.cpp uses direct residues and two adjacent buckets. The files without the _record suffix preserve the underlying earlier algorithms. instrument.py adds writes and the requested thread count.
- review/rank.hpp builds the common prefix rank. compare.cpp sorts the low 44 bits, enforces distinct ranks, round-trips the first stream and compares it to the second in each bucket. The first 154 parities rank the start. The low seven bits encode 2*(time-176)+mark_first. Rice gaps use 23 remainder bits. The transient streams are reproducible and omitted.
- review/bins.csv has counts and limb sums grouped by bit length, step, and category. review/witness.csv traces all 228 witness states. The first, bit, saved and matched logs record the search and comparison. The per-group logs alone do not establish set equality.
- replay/replay.cpp uses no search or rank-encoder headers. It decodes the Rice streams, maintains the half-open interval of lexicographic ranks at each prefix, and reconstructs every retained start by one-bit lifting. At depth i, changing the chosen lift adds 2^i to the initial state and 3^a to the current state. Use T once and extend. Reuse a prefix only if the next rank belongs to that interval. A direct tail walk classifies the event. It checks 111 across the prefix boundary and compares every event code. The replay cannot detect a shared omission.
- review/CYCLE.md gives the supplementary proof. review/lift.py, weighted.py and lift.cpp implement the upper bound. attack_inference/confirm_188.cpp and check_lift.py recompute it. The 188-level calculation is the one in this paper. Other computations in the checks are diagnostics.
- attack_filter and attack_exact contain adversarial tests. prior/starts includes earlier short checks and grouped logs. Its 69-group block enumeration is historical and differs from the new 67-group sorted search. prior/independent includes the source before instrumentation.

Questions for external review include parity coverage, both interval joins, correctness of the 178-bit boundary conditions, the effect of any shared code and rounding directions in the cycle bound. The algorithms and writing were produced with substantial AI assistance. The original question and earlier work are cited in the paper.
