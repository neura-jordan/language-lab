# A lower bound for a hypothetical cycle avoiding 7 modulo 8

**Scope.** Assume every element of a nontrivial positive cycle of the shortcut map that avoids the residue 7 modulo 8 is at least $B=2^{154}$. This follows from the first-event claim by considering the least element. The argument below gives a candidate lower bound of **33,090,096,406,613,735,079,145,986,301,633 odd inputs per least period**. Two implementations agree on the integer used in the proof. This is a conditional finite computation for review. It supersedes the short corollary in NOTE.md for this calculation. An earlier, larger bound from a separate weighted enumeration is outside this check.

## 1. An upper weight for each parity prefix

Take $h=188$, $C=1+1/(3B)$, $R=998837/1000000$ and $D=RC<1$. For a cycle state $x$ write $x_i=T^i(x)$, and $a_i$ for the number of odd inputs before step $i$. Define

$$A(x)=\max_{0\le i<h} D^i/x_i,\qquad P(x)=A(x)-D A(Tx).$$

The second maximum after scaling covers indices 1 through $h$. If $P(x)>0$, the first maximum is $1/x$, and $x_i>D^i x$ through $h$. Each odd step multiplies the input by $(3/2)(1+1/(3x_i))$, so $x_i\le C^i3^{a_i}x/2^i$. Therefore

$$xP(x)\le\min_{1\le i\le h}\left(1-\frac{(2R)^i}{3^{a_i}}\right).$$

Write $W=2^{48}$. Start with $w=W$ and update at each bit by taking the smaller of the previous weight and

$$W-\left\lfloor W(2R)^i/3^{a_i}\right\rfloor.$$

This rounds the upper bound upward. A nonpositive weight cannot contribute. Suppress a third consecutive one because three odd inputs are equivalent to a mark. The surviving nodes at depth $h$ represent **904,832,935,058,985,047** distinct words. A forward recurrence needs only the odd count, trailing run and integer weight. It merges states by these fields and adds their multiplicities.

## 2. Propagating the low bits through both children

A length-$i$ word specifies one residue class modulo $2^i$. Let $x_0$ in this paragraph mean its representative in $[B,B+2^i)$. The two child representatives are $x_0$ and $x_0+2^i$. Their states after $i$ steps differ by $3^{a_i}$, an odd number. Thus the next parity choices are opposite.

Store $j=T^i(x_0)\bmod 1024$ and a lower bound $e$ on $x_0-B$. Set the root to $(j,e)=(0,0)$. For each parent consider both possible lifts $y=j,j+1024$ modulo 2048. Use, **together**, the pair of pre-step states

$$y,\qquad y+3^{a_i}\pmod{2048}.$$

Each parity chooses its own child in the word recurrence. Each child's new stored state is the shortcut step of its pre-step value reduced modulo 1024. This is well defined since inputs differing by 2048 have identical parity and their images differ by a multiple of 1024.

The first child keeps offset $e$. The second rounds $e+2^i$ down to the largest available grid value. The grid starts at 0 and, at every step $i\ge144$, adds $2^i$ and $2^i+2^{i-1}$. Thus every retained offset stays a lower bound. The calculation adds the child bounds for each of the two lifts and takes their maximum. Dropped children have zero cost. The true lift is covered. Allowing more freedom in later choices can only increase the bound. This covers all possible starts regardless of untracked high bits.

## 3. Terminal cost and the whole tail

At depth $h$ each candidate is of the form $x_0+n2^h$ with $n\ge0$. For $2^t\le n<2^{t+1}$, different $n$ give different continuation words of length $t$ since the representatives are distinct modulo $2^{h+t}$. In a least period every start is distinct. Let $f_t$ count length-$t$ binary words without 111. Its generating function is $(1+z+z^2)/(1-z-z^2-z^3)$, so $\sum f_t/2^t=14$. Ignoring the run crossing the boundary only enlarges the count.

Use units of $1/(BW)$ for the sum of positive $P$. Each leaf is charged

$$\left\lceil\frac{w B}{B+e}\right\rceil + \left\lceil\frac{14wB}{2^h}\right\rceil.$$

The first term covers $n=0$ and the second covers all positive $n$. Each is an integer upper bound. The worst-case word count times the maximum leaf cost needs 108 bits, below 128. The root value is

$$J=1990860054272805171220274017.$$

The finite sum over a period satisfies

$$(1-D)\sum A(x)=\sum P(x)\le\sum P_+(x)\le J/(BW).$$

## 4. A block of 19 states

Let $H=\sum 1/x$ over one least period. Within a block of length 19 use $s_i=3^{a_i}/2^i$ relative to its first state. Choose $j$ minimizing $s_j$ over indices 0 to 18. Then $a_i-a_j\ge \lceil(i-j)\log_3 2\rceil$. For $u(k)=2^k/3^{\lceil k\log_3 2\rceil}$,

$$1/x_i\le C^{18}(s_j/s_i)/x_j\le C^{18}u(i-j)/x_j.$$

The maximum sum of $u(i-j)$ over the 19 possible choices of $j$ equals $3130233/262144$, using only rational comparisons with powers of 3. The largest reciprocal in a block is at most $D^{-18} A$ at its first state. Sum the inequalities over every block start in the periodic continuation. Each reciprocal is counted 19 times. Therefore

$$H\le \frac{C^{18}}{19D^{18}}\frac{3130233}{262144}\frac{J}{BW(1-D)}.$$

Split $H=E+O$ by parity. Since the map permutes a least period, $H\le2E+2O/3$, hence $O\le3H/4$. Multiplying the step ratios for period $K$ and odd-input count $q$ gives

$$0<3\Lambda(K,q)=3(K\ln2-q\ln3)=3\sum_{x\text{ odd}}\ln(1+1/(3x))\le O.$$

## 5. Exact separation

Let

$$X=(48990081983756197385284444567964,30909300353456794322249794127927),$$
$$Y=(3456479965974452268626125476129,2180796053156940756896192173706).$$

The determinant is 1. In units of $10^{-41}$ the upper bound on $O$ is 12,818,674,256. The lower bound on $3\Lambda(X)$ is 14,001,192,981 and the upper bound on $3\Lambda(Y)$ is −5,739,709,593. These signs and inequalities use rational bounds from the positive series for $\log((1+z)/(1-z))$ with explicit geometric remainder. The two checkers use different log decompositions.

Write $(K,q)=aX+bY$ with integer coefficients. If $a\le0$, positivity of $q$ forces $b>0$, contradicting positivity of $\Lambda$. Thus $a\ge1$. If $b\le0$, then $3\Lambda(K,q)\ge3\Lambda(X)$, contradicting the bound on $O$. Therefore both coefficients are positive and $q\ge X_2+Y_2=33090096406613735079145986301633$.

## Verification

The exact command for the root is `python3 -B lift.py 10 1 1 188` after compiling lift.cpp. The defaults give a different exploratory run. weighted.py supplies shared constants, integer logarithm comparisons, and a separate weaker calculation. The sibling attack_inference directory implements the 188-step root independently using confirm_188.cpp. Its check_lift.py with --full recomputes the root and checks the arithmetic. The independent calculation begins with the minimum assumption. Neither code proves that a hypothetical cycle exists or excludes all larger ones.
