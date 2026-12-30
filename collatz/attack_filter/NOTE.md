# Can the prefix test hide a late first event?

I found no such start. An independent inequality verifies the descent test through step 227 for **every** integer start at least 2, even if marks are ignored. The large residue join is outside this check.

## An additive bound

Let $v_i$ be the parity of $T^i(x)$ and $a_i$ the number of earlier odd inputs. Stop at the first $j\ge 1$ with $3^{a_j}<2^j$. Equality is impossible at positive times. Every earlier positive prefix forces $T^i(x)>x$ by dropping all the additive terms. At the stop, unrolling gives

$$
\frac{2^j T^j(x)}{3^{a_j}}
= x+\frac13\sum_{i<j}v_i\frac{2^i}{3^{a_i}}
\le x+\frac{a_j}{3}.
$$

Each fraction is at most one by minimality of $j$. If descent fails there, writing $a=a_j$ gives

$$
x\le\frac{a3^a}{3(2^j-3^a)}.
$$

For each $j$ this increases with $a$, so test the largest $a$ with $3^a<2^j$. Over $1\le j\le227$ the largest integer floor is 3,326 at $(j,a)=(149,94)$. Exact iteration for 2 through 3,326, ignoring marks, found no disagreement between the first failed prefix and first descent through 227. This also handles equality of the state with its start.

The same identity, reduced modulo $2^{178}$ at $j=178$, gives the proposed representative since every power of three is invertible there. It holds for any word, independently of the upper bound on its additive part. Distinct starts in the search range cannot share a word, as they would be congruent modulo $2^{178}$.

## Exactly which events survive?

A state is a mark exactly when it and its next two successors are odd. Thus 178 bits exclude marks at times 0 through 175. The prefix test excludes descents through 178 inclusive. A first mark at 176 or 177 without a simultaneous descent forces all remaining steps through 178 to increase. Consequently the filter retains exactly starts whose first event is later than 178, or is a mark alone at 176, 177 or 178. This includes starts with no event by 227 if any exist. A simultaneous mark and descent at 178 fails the filter.

## Full-width stress test

For $x=t2^{135}-5$, $1\le t\le2^{19}$, the initial 45 blocks are 110. Each starts at $u\equiv3\pmod8$, increases at both odd steps, and ends at $(9u+5)/8>u$. No mark crosses a block ending in zero. Hence $T^{135}(x)=9^{45}t-5$.

One check directly iterated states for all 524,288 starts from that point and replayed every event at 176 or later from time zero. A second check recursively chose the 19 low bits of $t$, pruning by prefix coefficients and triples. After $i$ bits, adding $2^i$ to $t$ shifts the state at step $135+i$ by the current power of three, so each branch toggles the next parity. It then classified events by the first failed coefficient and first triple, reading through bit index 229 to detect marks at 227.

Both checks gave the same 48 starts and first events, with maximum 189. Examples use the parameter $t$ above.

| First event | Count retained | Example $t$ |
|---|---:|---:|
| Mark at 176 | 2 | 246832 |
| Mark at 177 | 10 | 55630 |
| Mark at 178 | 2 | 211438 |
| Both at 180 | 1 | 220120 |
| Both at 181 | 1 | 494729 |

Skipping marks at 176 and 177 changed 12 event times. Giving marks priority changed two categories. Both errors were deliberately introduced as controls. Run `python3 -B test_filter.py` to repeat the checks, including direct replay of the proposed step-227 witness.
