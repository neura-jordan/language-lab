# A sign transition for greedy parking on a path

**Main finding.** Visit a path in random order, accepting each unblocked vertex. Reweight each permutation by x raised to the number accepted. The sign of the covariance between the two endpoint indicators flips asymptotically n/3 times as x runs from 0 to 1. The proof gives the limiting distribution. On the 5-vertex path the determinant, multiplied by (5!)^2, is 16 x^4 (84x-25), exhibiting the first flip.

## Discovery sequence

1. I chose the model, its size tilt and endpoint indicators. I supplied the first-vertex recurrence. I asked whether the usual parity sign might persist for every positive tilt and also looked for real-rooted coefficient polynomials.
2. The exact Python search in explore.py produced a table of coefficient signs through n=60. In explore.out the columns are n, A, B, C and the determinant multiplied by (-1)^(n+1). Signs run in descending degree with trailing zero coefficients omitted. The exclamation marks in the last column mark a failure of the test for exclusively nonpositive roots. The ordinary parity sign conjecture fails starting at n=5. The alternating coefficients suggested searching for positive zeros.
3. The exact second search in investigate.py counted distinct roots after removing powers of x through n=41. Its columns are n, degree, number of roots in [0,1], number in [1,infinity) and the last coefficients after replacing x by x+1. Every available root lay in (0,1), suggesting the exact finite conjecture N_n=floor((n-2)/3).
4. I derived the matrix generating function, identified the pole cancellation and proved the main asymptotic theorem in frozen.md. The scripts performed algebra, root counts and finite checks. They did not supply the proof, choose its model or generate the hypotheses autonomously. The five files in frozen.sha256 were hashed before looking up literature. A local hash records content and cannot independently verify chronology.
5. After the initial literature check I derived the four extensions. interior.md gives an O(1) counting error on compact interior intervals and local root spacings. edge.md gives the fixed-index largest roots, including a relative correction of order 1/n. lower.md gives three residue-dependent inverse-cubic limits for the smallest roots. parity.md compares fixed tilts above and below one.
6. As a second calculation, asymptotics.py multiplies the three series by V and recursively computes their integer coefficients after scaling by n!. The factor at convolution index k is binomial(n,k)(k-1)x^floor(k/2). An independent enumeration of permutations through n=9 in brute.py matched the first recurrence, and both recursions matched through n=41.
7. Exact sign certificates now reach n=300. After dividing out the guaranteed power of x and mapping x=z/(1+z), clear the denominator to obtain a degree d polynomial in z. I first tried taking one rational approximation of a geometric mean of adjacent coefficient ratios per interval. That bracketing heuristic fails at n=96, index 5, as preserved in heuristic.py. Adding three intermediate rational points between the estimates gives d observed sign changes for every 2<=n<=300. Each sign is computed by exact integer arithmetic. The intermediate value theorem and the degree bound make this a proof on that finite range. The all-n equality is open in this investigation.

## Reproduction

Use Python 3 with SymPy and mpmath, keeping assertions enabled. The exploratory scripts ran with SymPy 1.14.0. Each successful script has a corresponding .out file. The numerical root solver in asymptotics.py compares the predicted scale to a nearby root. Those numerical comparisons do not certify its order among roots.

    python3 explore.py
    python3 investigate.py
    python3 brute.py
    python3 certificates.py 300
    python3 asymptotics.py 300
    sha256sum -c frozen.sha256
    sha256sum -c checks.sha256
    sha256sum -c edge.sha256
    sha256sum -c extra.sha256

The optional command python3 heuristic.py 96 intentionally reproduces a failed assertion.

## Scope of the literature check

I searched public web and arXiv results for random greedy independent sets, parking, endpoint covariance, tilted or biased random sequential adsorption, generating-function zeros, correlations and full counting statistics. I found the following close precursors.

- M. D. Penrose and A. Sudbury, [Exact and approximate results for deposition and annihilation processes on graphs](https://arxiv.org/pdf/math/0503519), Theorem 5, 2005. This gives the usual bipartite parity sign in the unweighted model.
- P. L. Krapivsky, [Large Deviations in One-Dimensional Random Sequential Adsorption](https://arxiv.org/pdf/2009.08609), Physical Review E 102, 062108 (2020), Section II B and equations (33)-(38). These cover one-boundary probabilities at unit tilt, the scalar counting series and its principal pole.
- G. De Smedt, C. Godrèche and J. M. Luck, [Jamming, freezing and metastability in one-dimensional spin systems](https://arxiv.org/pdf/cond-mat/0202465), Section 3.4, 2002. The dimer-deposition counting series is equivalent after the path length is shifted by one and the activity variable is changed. Greedy independent vertices of an n-path correspond to greedy edges of an (n+1)-vertex path.

I found no source establishing this weighted two-endpoint sign-change count or either edge law. Priority remains unverified. Mathematical checks here are independent of any priority claim.
