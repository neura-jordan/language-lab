# Language Lab

Two computational working papers on what mathematical searches can establish, and where they can fail.

[Interactive research page](https://language-lab-research.airjordan.chatgpt.site/) · [Review priorities](REVIEW.md) · [MIT + NO CLAUDE 1.0](LICENSE)

**Version 1.0 · 29 December 2026 · Awaiting independent review**

| Working paper | Result | Start here |
|---|---|---|
| [A sharp first-event bound for the shortcut Collatz map below 2¹⁵⁴](collatz/FirstEvent.pdf) | A finite computation gives a maximum of 227 steps before descent or a visit to 7 modulo 8. | [Reproduction guide](collatz/README.md) · [Witness](collatz/review/witness.csv) |
| [When a symbolic solver changes its language](equations/LanguageLimits.pdf) | On one million synthetic equations the best variant recovered 438,763 exactly. All variants failed on three held-out families. | [Reproduction guide](equations/README.md) · [Results](equations/Recovery.csv) |

## Verify the published records

From the repository root, run the following with Python 3.9 or newer. It uses only the standard library and reads local files.

```sh
python3 verify.py
```

This verifies both file manifests, checks all 228 states of the Collatz witness, sums the event histogram and recounts the million-case outcomes against the reported table. It cannot detect a case missing from both searches or independently establish that a recovered equation is correct.

For the more extensive checks, use a fresh Linux checkout. Each guide lists the compiler, libraries and disk requirements.

```sh
bash collatz/quick.sh
bash equations/quick.sh
```

Each directory also provides a `full.sh` script for a separate clean checkout. The full Collatz computation needs at least 18 GB of free temporary space.

## 01 · A finite Collatz result

Halve an even integer. For an odd integer multiply by 3, add 1 and halve the result. Count from time zero until the state is strictly smaller than the starting integer or leaves a remainder of 7 on division by 8.

For starts from 2 through 2¹⁵⁴ − 1, two computations found a maximum of **227**. One [trajectory](collatz/review/witness.csv) attains it. A third program reconstructed and checked all 1,820,181,220 retained records. A shared omission remains possible. The claim concerns the **first event** only. It leaves the general Collatz conjecture open.

[Read the paper](collatz/FirstEvent.pdf) · [Check a single orbit](collatz/spot.py) · [Inspect the decoder](collatz/replay/replay.cpp) · [Review the cycle calculation](collatz/review/CYCLE.md)

## 02 · Does exchanging partial equations lead to discovery?

Three AI designers each supplied two response families without seeing the solver. One family per designer had unlabeled practice data. The other three families were held out. All methods saw the same 76 readings per case and had a 500 CPU-second ceiling per million cases, including a historical charge.

| Search | Exact equations | Rate |
|---|---:|---:|
| No learned pattern memory | 438,763 | 43.8763% |
| Independent searches | 429,139 | 42.9139% |
| Matched messages | 428,632 | 42.8632% |
| Shuffled messages | 426,276 | 42.6276% |
| Original frozen solver | 0 | 0.0000% |

Two reference runs exceeded the ceiling. All four optimized searches finished within it and reproduced every prediction byte for byte. The methods differed in actual CPU time. The million equations are draws from six synthetic families.

No method solved any of the 499,999 cases from the three held-out families. The available formulas could not represent their behavior. For 70,076 cases, a simpler law also agreed at every allowed input. Even perfect observations inside the allowed range could not distinguish those alternatives.

Only one equation was recovered exclusively by the matched-message method. Removing a competing formula restored the independent search's correct answer. The evidence points to a change in selection. We found no transferable mathematical operation unique to collaboration.

[Read the paper](equations/LanguageLimits.pdf) · [Protocol](equations/PROTOCOL.md) · [Compute costs](equations/Costs.csv) · [Paired results](equations/Pairs.csv) · [Intervention](equations/ablation.log)

## Provenance and license

The human project lead set the questions and requested the controls. OpenAI models designed algorithms, ran experiments, wrote code and prepared the manuscripts. Internal checks share infrastructure. Neither paper has received external peer review.

The original research, code, documentation and data in this release are available under [MIT + NO CLAUDE 1.0](LICENSE) (`LicenseRef-MITNC-1.0`). This is a source-available license with an explicit Anthropic exclusion. The [versioned license template](https://github.com/the-shop/mitnc/blob/main/versions/MITNC-1.0/LICENSE) is maintained by The Shop. Third-party publications referenced in the papers remain under their own terms.
