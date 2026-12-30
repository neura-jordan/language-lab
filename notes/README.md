# Language Lab working papers and review materials

Manuscripts dated 29 December 2026 · Published for review on 30 December 2026 · MIT + NO CLAUDE 1.0

[Parking.pdf](Parking.pdf) contains two proposed theorems about random greedy parking. [Review.pdf](Review.pdf) contains a correction to the scope of a Navier-Stokes estimate, a new directional proposition, an audit of a previous Collatz enumeration and a separate asymptotic argument.

## Read the evidence in order

1. Read [the blind discovery record](independent/README.md) and [the original proof](independent/frozen.md). An AI researcher working in a separate context selected the model, the statistic, the conjecture and the proof technique before any literature queries on that problem. Digests identify the original text. They do not independently verify when it was produced. Prior knowledge from model training is possible.
2. Read [the general proof](engine/general.md). After seeing the first result, the second AI researcher designed a new measurement table, arithmetic search grammar, ranking objective and nullspace fit. The learner received shuffled channels and exact values, with endpoint labels withheld from the fit. The label interpretation and analytic proof came from AI analysis. The closest related publications we identified are listed in the paper. No external peer review has taken place.
3. Inspect [the search](engine/search.py), [the held-out trials](engine/trials.json) and [the matched alternatives](engine/challenge.csv). The test uses new lengths and products of three factors. All lengths come from the same family. No claim about general superiority across domains follows. The two rank certificates address the asymptotic result. They are independent of the search scores.
4. Read [the fluid code](ns/Fluid.lean), [the Collatz lemmas](collatz/Lifting.lean) and [the additional enumeration](collatz/carry.cpp). The formalization covers the named lemmas only. The earlier two release studies and their original verification packages remain available on the [research site](https://language-lab-research.airjordan.chatgpt.site/).

The principal unresolved questions are whether the endpoint count reaches the upper bound at every length, whether the unrestricted-degree classification works beyond distance twelve, and whether the statements have already appeared under different terminology. The fluid and Collatz findings each concern a narrower mathematical question than the corresponding global problem.

## Quick checks

Use Python 3.11 or newer on Linux. From the extracted directory run the following commands in an environment where you want the dependencies installed.

```sh
python3 -m pip install -r requirements.txt
python3 -B quick.py
```

The quick script verifies file hashes, reproduces the 299 finite root counts and both sets of exact ranks, and checks the saved score and coverage totals. It reads the Lean logs. It does not run Lean, regenerate the held-out data or enumerate all starts.

## Extended replication

```sh
bash repeat.sh
bash repeat.sh --count
```

Choose the first command for the model and small checks or the second for those checks plus a fresh 49-group Collatz enumeration. These scripts use a temporary directory. Use 64-bit Linux with GCC, OpenMP and assertions enabled. Three threads are used for the full count by default. Allow several GiB of memory. The script checks every new group against the stored CSV. No intermediate orbit database is needed. The older two full record enumerations are separate.

For the Lean checks use Lean 4.19.0, mathlib v4.19.0 and the included Lake project.

```sh
lake update
lake exe cache get Mathlib.Analysis.ODE.Gronwall Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds Mathlib.Tactic.FieldSimp Mathlib.Tactic.Linarith Mathlib.Tactic.Positivity Mathlib.Tactic.Ring
lake env lean ns/Fluid.lean
lake env lean collatz/Lifting.lean
```

The supplied transcripts were produced with the tagged Lean release and a local copy of the matching mathlib sources and binaries. No local cache is included. In report, run python3 -B chart.py and compile Parking.tex and Review.tex with XeLaTeX. The embedded chart is already supplied.

## How the inference worked

For q equal to twice the blocking distance plus one, the training lengths are 6q+1, 7q+2 and 8q+3. We count sign changes of exact differences between monomials, ignoring zeros. The grid combines multiples of 1/64 and dyadic points near both endpoints. An initial threshold of two at every length yielded a trivial model at distance three. The record in engine/v0 preserves the interrupted first run. Its original script can generate exceptionally large unfiltered comparison lists.

The revised program fits a separate row space at each integer cutoff from two to the best worst-case training score. At length 10q+1 a validation positive has at least the larger of three and that best training score. The program chooses maximum F1, breaking ties by larger nullspace dimension and higher cutoff. It then scores disjoint three-factor products, using up to 240 predictions per distance, with an equal number of uniformly sampled disjoint comparisons without replacement. The control can overlap the chosen list. Each comparison gets the same evaluation grid and data. The fitting cost is additional. This is a selection experiment and carries no matched wall-clock claim.

The matched stress test uses a fourth unused length per distance, retains the left side and label sum and replaces the right with a disjoint product with different label multiplicities. A missing substitute is recorded as an empty cell. The selected and rival comparisons get the same 319 activity values. Repeated variables and shared data make the rows dependent. A grid gives a lower bound on crossings. The exact single-path endpoint counts instead rely on rational sign brackets plus a degree bound.

## Scope of the software

This release contains working papers awaiting external review. The supplementary edge calculations and failed tests are historical research material. Neither is needed to establish the main results. The license file contains the project's existing custom terms. Third-party libraries and publications retain their own terms.
