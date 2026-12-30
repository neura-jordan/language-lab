# Independent check of the 19-step and residue arguments

**Verdict.** I found no error in the intended configurations. Both results require a nontrivial positive cycle avoiding $7\bmod8$ to have minimum at least $B=2^{154}$. I took that minimum bound as given.

| Method | Upper bound on $10^{41}\cdot3\Lambda$ | Lower bound on $10^{41}\cdot3\Lambda(X)$ | Odd inputs per least period |
|---|---:|---:|---:|
| Weighted, $h=204$ | 48,266,580,681 | 48,439,450,543 | $q\ge20005320087672090537768833259397$ |
| Lift, $h=188$ | 12,818,674,256 | 14,001,192,981 | $q\ge33090096406613735079145986301633$ |

I independently recomputed the full lifted root **1990860054272805171220274017** in a fresh C++ implementation. It agrees exactly with the original result. I also reproduced the weighted calculation using blocks ending in zero. Both implementations of the full lift use the same mathematical relaxation. A separate top-down Python recursion agreed with the original driver on three smaller inputs.

## 19-step estimate

Let $x_i$ be the shortcut states in a block and $s_i=3^{a_i}/2^i$, where $a_i$ counts odd inputs before position $i$. Write $x_i=x_0s_i f_i$. The exact product of correction factors lies in $1\le f_i\le C^{18}$, with $C=1+1/(3B)$. Choose $j$ minimizing **$s_j$**. This choice avoids any reliance on the least actual state being at the same position.

Write $U(d)$ for the largest number at most one of the form $2^d3^e$ with $e$ integral. Then

$$
\frac{1}{x_i}=\frac{1}{x_j}\frac{s_j}{s_i}\frac{f_j}{f_i}
\le \max_k\frac1{x_k}\,U(i-j)C^{18}.
$$

The maximum over $j$ of $\sum_{i=0}^{18}U(i-j)$ equals $3130233/262144$. Each reciprocal occurs 19 times among the cyclic blocks, including those crossing the period boundary. For $R=998837/1000000$, $D=RC$, each block maximum is at most $A(x_0)/D^{18}$. The even and odd reciprocal sums satisfy $E>O/3$ by invariance under the map. These facts imply

$$
3\Lambda\le O\le\frac{3}{4}\frac{3130233}{262144\cdot19R^{18}}\sum A.
$$

The factors $C^{18}$ cancel. This matches both programs.

Rechecking the predecessor inequalities exposed a missing factor of two in my first derivation. I corrected that separate argument and its checker. The 19-step and residue proofs do not depend on it. For a parity word $v$, let $H_v$ denote the reciprocal sum over states with that prefix. Writing $L=H_{10}$ gives

$$
E=2H_{00}+\sum_{10}\frac{2}{3x+1},\qquad
L=2H_{010}+\sum_{11}\frac{2}{3x+1}.
$$

Thus $2H_{00}\ge E-2L/3$ and $2H_{010}\ge L-2(O-L)/3$. The corrected weighted argument gives $3\Lambda<0.537938\cdot10^{-30}$, still below its lattice threshold.

## Residue recursion

- At depth $i$, the representative $x_0$ in $[B,B+2^i)$ and its translate $x_0+2^i$ have the same first $i$ bits. Their states at $i$ differ by $3^a$, which is odd. Given $j=T^i(x_0)\bmod P$, the possible pairs modulo $2P$ are $(j,j+3^a)$ and $(j+P,j+P+3^a)$. Applying one step modulo $P$ is well-defined. The actual pair is covered by one of the two sums in the maximum. Allowing independent choices deeper in the recursion can only enlarge the bound.
- The lower child's grid remains a prefix of the next grid. For the higher child the new offset is rounded **down** from $e+2^i$, preserving a lower bound. The residue modulo 3 is updated separately. When that filter is enabled, omitting the first representative divisible by 3 is valid because a positive cycle must contain an odd step, after which divisibility by 3 never returns.
- With $W=2^{48}$ each slack is rounded upward as $W-\lfloor W(2R)^i/3^a\rfloor$. A discarded nonpositive prefix has zero positive contribution. At depth $h$, scaled weight $w$ gives first-representative cost at most $\lceil wB/(B+e)\rceil$ in units $1/(BW)$. The remaining intervals $[B+2^{h+j},B+2^{h+j+1})$ admit at most $t_j$ extensions of a fixed prefix. Summing gives the tail $\lceil14wB/2^h\rceil$ since $\sum t_j/2^j=14$.
- For $(10,1,1,188)$ the independently counted $904832935058985047$ positive words imply a 108-bit worst-case sum. The largest row stride times grid length is $1024\cdot89=91136$. Root residue zero modulo 1024 is correct. These checks concern this configuration.

## Independent full implementation

The second program generates each positive prefix weight using GMP integer arithmetic, then recursively merges subtrees when their two children and displacement coincide. This preserves the leaf count with multiplicity. It reads no graph, weights, root or external input from the first implementation.

Write $3^a=2d+1\pmod{2048}$, $P=1024$, and let $T$ denote the shortcut map. For a representative with state $y$ known modulo $P$, the two child states after the next step are

| Low representative | $T(y)$ | $T(y+3^a)$ |
|---|---|---|
| $y=2t$ | $t$ | $3(t+d)+2$ |
| $y=2t+1$ | $3t+2$ | $t+d+1$ |

All entries are residues modulo $P$. Increasing $y$ by $P$ toggles bit 9 in both child residues simultaneously. The program computes the two possible sums and retains their maximum. It stores each row in residue order and computes the high-child grid index directly from the top bit of the previous offset. At the leaf, offsets are expressed in units of $2^{143}$, so the scaled denominator uses $B/2^{143}=2048$. The tail becomes $\lceil7w/2^{33}\rceil$.

The computation traversed 14,750 subtree classes with 383,634 rows of 1,024 residues. Peak storage for live tables was 630,325,248 bytes. The Python verifier takes the integer root directly from program output and recomputes the final bound using rational arithmetic.

## Reproduction

Run `python3 -B check_lift.py --full` in this directory. This requires Python 3, a C++17 compiler named `g++` with unsigned 128-bit integers and the GMP development libraries. The executable is built in a temporary directory. Without `--full` the checker reads the saved `confirm_188.log`. The file `full_check.log` records the complete check, including three optional small comparisons.

Pass the directory containing the original `lift.py`, `lift.cpp` and `weighted.py` as an additional argument to compare the small roots. Exact equality held for $(p,M,b,h,m)=(1,1,0,154,153),(2,3,1,155,153),(3,1,2,156,152)$, using the first five command-line arguments of the driver. The independent recursion explores reachable states from the root and uses direct binary rounding, without the C++ table layout.

For both lattice checks, the second vector $Y$ has $10^{41}\cdot3\Lambda(Y)<-5739709593$. Each first vector $X$ has the positive lower bound in the table. Since the determinant is one, the positive-$q$ and positive-$\Lambda$ conditions force a positive coefficient of $X$. The upper bound then forces a positive coefficient of $Y$, giving $q\ge X_2+Y_2$.
