# Where independent checks would help most

Please report the smallest reproducible discrepancy you can find. Include the commit, the command or derivation, what you expected and what you observed. A mathematical objection is useful even without running the code.

## Parking reversals

1. Independently reconstruct the generating functions. Test whether the ordering of the three closest poles and the compact-interval error estimates in the [paper](notes/Parking.pdf) hold throughout the stated domain.
2. Check [the rank calculations](notes/engine/ranks.py) against the [second recurrence](notes/engine/verify_ranks.py). Both are independent of the empirical scores. The finite conjecture still needs a proof beyond the tested lengths.
3. Check [the shuffled-channel search](notes/engine/search.py) and [the matched controls](notes/engine/challenge.py) for information that could have influenced selection. The observations are dependent within each experiment.

## Directional growth and the additional count

1. Challenge the estimates of the pressure derivatives and the local Fourier projection in the [review note](notes/Review.pdf). The bootstrap uses a small-error condition. The [formal lemmas](notes/ns/Fluid.lean) do not verify the full continuum proof.
2. Rederive the circular bin boundaries in [the third enumeration](notes/collatz/carry.cpp). The count tests for omissions inside the parity filter. All three methods rely on the reduction itself.
3. Audit the terminal bits, minimum rotation and three independent walk segments in the proposed asymptotic count.

## First-event bound

1. **Coverage.** Rederive the exclusion of short starts and the admissible parity prefixes in [sections 2 and 3](collatz/FirstEvent.pdf) without using the program's recurrence. An omitted case could pass both searches and the decoder.
2. **Arithmetic at the cuts.** Check signs, wraparound, equality and the first step after each cut in the [first](collatz/review/independent.cpp) and [second](collatz/review/descend.cpp) enumeration. Check the forbidden run of three odd steps across the boundary. A mark at time zero counts. Simultaneous events count as descents.
3. **Set equality.** Reconstruct a prefix from a reported rank independently of the [rank code](collatz/review/rank.hpp) and [replay](collatz/replay/replay.cpp). Check duplicates and substitutions as well as aggregate counts.
4. **Cycle argument.** Audit the [paired lifts, rounding and infinite tail](collatz/review/CYCLE.md) separately. The cycle result depends on the finite computation.

A late first event would contradict the proposed upper bound. A nonconvergent orbit is unnecessary to falsify this claim.

## Equation recovery

1. **Blinding.** Inspect the [protocol](equations/PROTOCOL.md), [design contract](equations/CONTRACT.md) and [frozen file list](equations/BLIND.sha256). The checksums protect file identity. They are not independent timestamps. The families are now public.
2. **Expressibility.** Challenge the algebraic ceiling in section 5.4 of the [paper](equations/LanguageLimits.pdf). Compare the [scorer](equations/lab/grade.cpp) with the [second checker](equations/lab/certify.cpp), including multiplied numerator and denominator pairs.
3. **Identifiability.** Find an allowed control for which one of the 70,076 [flagged cases](equations/lab/pairs.cpp) differs from its comparison law. Distinguish identity over all admissible controls from identity over the larger grading interval.
4. **Causality.** Inspect [row 320629](equations/ablation.log) and the [intervention](equations/counterfactual.cpp). The correct support was available in all three learned libraries. A distinct collaboration claim would need a genuinely new operation, an intervention removing it and evidence of transfer to a fresh family.

For performance comparisons include CPU model, compiler flags, the [time accounting](equations/Costs.csv) and each solver's abstentions. Retain the held-out failures in the denominator.
