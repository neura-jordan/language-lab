# Uniform spacing in the interior

This refinement was developed after the initial literature check. In the notation of frozen.md, on every compact [a,b] in (0,1) all zeros are simple for sufficiently large n. For the number of sign changes one has the sharper estimate

    N_n((a,b)) = n(theta(b)-theta(a))/pi + O_{a,b}(1).

Consecutive roots x_i,x_{i+1} inside that interval satisfy

    x_{i+1} - x_i = pi / (n theta'(x_i)) + O_{a,b}(n^{-2}).

Indeed the normalized determinant from the main proof, divided by 2|K|, is cos(phi_n(x))+epsilon_n(x) with phi_n=n theta-arg K and |epsilon_n|=O(eta^n). The error has derivative O(n eta^n), enlarging eta<1 if needed. To justify this, on each fixed contour used in the proof one can differentiate the remainder integrand in real x. Its derivative is uniformly bounded on the compact contour and local closed parameter interval, so the remainder coefficient and its derivative are both O(R^{-n}). Differentiating explicit pole terms and normalizing factors contributes at most an extra factor of order n to the bounds already obtained, since the poles, amplitudes and their first derivatives are smooth, with every denominator bounded away from zero.

Work on a slightly enlarged compact interval. There phi_n' is bounded below by a positive constant times n. All roots must lie in the disjoint phase windows of radius pi/4 centered at pi/2+k pi. Each complete window contains exactly one simple zero because the boundary signs differ and the derivative inside it has constant sign and magnitude at least a positive constant times n. Its phase differs from the center by O(eta^n). There are at most two partial windows on restriction to [a,b]. This proves the count. The spacing follows from consecutive phases differing by pi+O(eta^n), the mean value theorem and smoothness of theta and arg K on the enlarged interval.
