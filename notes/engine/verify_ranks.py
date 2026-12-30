"""Independent finite check for general.md with integer arithmetic modulo 1009.

Run as python3 verify_ranks.py. Requires Python 3.8+ and SymPy, used only
for primality and the integer cyclotomic polynomial. Does not import ranks.py.

The reduction of a matrix of rationals modulo a prime gives a lower bound
on its rational rank whenever all denominators are units. All divisions here
are by modular inverses, so a nonunit would raise an error. Full ranks here
prove full rational ranks. These computations do not evaluate any poles or
estimate analytic functions numerically.

With the notation of general.md, differentiate J/y^d = U+(P/y^d)V.
The U' and (P/y^d)V' terms cancel. Since V' = -q y^d J, this gives

    (y^(-2d) V')' = q V sum_{a=1}^d a u^a y^(-a-1).

For V[k,m] = [u^k y^m]V this becomes

    m(m-q) V[k,m] = q sum_a a V[k-a,m-q+a].

The exceptional powers are fixed by V(0,u)=1 and [y^q]V=-1.
Indeed U=O(y) and V=1+O(y^(d+1)), so J=P+O(y^(d+1)).
This independently determines V without computing a series for J.
"""
from collections import defaultdict

from sympy import cyclotomic_poly, isprime, symbols

PRIME = 1009


def divide(a, b):
    return a * pow(b, -1, PRIME) % PRIME


def row_rank(rows):
    """Ordinary elimination by columns, modifying rows in place."""
    width = len(rows[0])
    assert all(len(row) == width for row in rows)
    rank = 0
    for column in range(width):
        pivot = next((j for j in range(rank, len(rows)) if rows[j][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        lead = rows[rank]
        for j in range(rank + 1, len(rows)):
            if rows[j][column]:
                scale = divide(rows[j][column], lead[column])
                rows[j] = [(v - scale * w) % PRIME for v, w in zip(rows[j], lead)]
        rank += 1
        if rank == len(rows):
            break
    return rank


def denominator(d, depth):
    """Compute Taylor coefficients by the second-order equation above."""
    q = 2*d + 1
    V = [{0: 1, q: -1}]
    for k in range(1, depth+1):
        current = defaultdict(int)
        for a in range(1, min(k, d)+1):
            for m, coefficient in V[k-a].items():
                e = m + q - a
                assert e > d and e != q
                current[e] += divide(q*a*coefficient, e*(e-q))
                current[e] %= PRIME
        V.append(dict(current))
    return V


def powers(alpha, limit):
    depth = len(alpha)-1
    result = [[1] + [0]*depth]
    for _ in range(limit):
        last = result[-1]
        result.append([sum(last[i]*alpha[k-i] for i in range(k+1)) % PRIME
                       for k in range(depth+1)])
    return result


def boundary_series(d, depth):
    q = 2*d + 1
    V = denominator(d, depth)
    limit = max(max(v) for v in V)
    alpha = [1] + [0]*depth

    def evaluate(k, table):
        return sum(c * table[m][k-j] for j in range(k+1)
                   for m, c in V[j].items()) % PRIME

    # At order k the coefficient of alpha[k] is -q.
    for k in range(1, depth+1):
        alpha[k] = divide(evaluate(k, powers(alpha, limit)), q)
    table = powers(alpha, limit)
    assert all(evaluate(k, table) == 0 for k in range(depth+1))
    assert alpha[1] == divide(-2*q, (q-1)*(2*q-1))

    # b_i = -(h_i/q) integral_0^alpha y^(i-d) V'(y) dy.
    B = []
    for i in range(d+1):
        h = d + 1 + i
        series = []
        for k in range(depth+1):
            coefficient = 0
            for j in range(k+1):
                for m, c in V[j].items():
                    if m:
                        exponent = m + i - d
                        coefficient += divide(-h*m*c*table[exponent][k-j], q*exponent)
            series.append(coefficient % PRIME)
        assert series[0] == 1
        B.append(series)
    assert B[d] == [1]+[0]*depth
    return B


def log_vectors(B):
    result = []
    for b in B:
        derivative = [0]
        for k in range(1, len(b)):
            rest = sum(b[i]*derivative[k-i] for i in range(1, k))
            derivative.append((k*b[k] - rest) % PRIME)
        result.append([1]+derivative[1:])
    return result


def ratio_series(B, d):
    """Solve b_i f_i = T^h_i b_i(u/T) in the ring T^q = 1."""
    q = 2*d + 1
    result = []
    for i, b in enumerate(B):
        f = []
        for k in range(len(b)):
            current = [-sum(b[a]*f[k-a][j] for a in range(1, k+1)) % PRIME
                       for j in range(q)]
            exponent = (d+1+i-k) % q
            current[exponent] = (current[exponent] + b[k]) % PRIME
            f.append(current)
        result.append(f)
    return result


def mixed_vectors(B, d, depth):
    q = 2*d + 1
    ratios = ratio_series(B, d)
    phi = [int(c) for c in cyclotomic_poly(q, symbols("T"), polys=True).all_coeffs()[::-1]]
    degree = len(phi)-1
    assert phi[-1] == 1
    result = []
    for i in range(d+1):
        for j in range(i, d+1):
            row = []
            for k in range(depth+1):
                # Multiply independently computed ratio series, reducing
                # modulo T^q-1 before reduction modulo the monic Phi_q.
                v = [0]*q
                for a in range(k+1):
                    for h, m in enumerate(ratios[i][a]):
                        if m:
                            for l, n in enumerate(ratios[j][k-a]):
                                if n:
                                    v[(h+l) % q] += m*n
                for e in range(q-1, degree-1, -1):
                    c = v[e]
                    for l in range(degree+1):
                        v[e-degree+l] -= c*phi[l]
                row.extend(y % PRIME for y in v[:degree])
            result.append(row)
    return result


def main():
    assert isprime(PRIME)
    print("Independent matrix ranks using the second-order equation modulo", PRIME)
    print("d  depth   log      mixed")
    for d in range(1, 13):
        depth = d+3
        B = boundary_series(d, depth)
        log_rank = row_rank(log_vectors(B))
        mixed_rank = row_rank(mixed_vectors(B, d, depth))
        target = (d+1)*(d+2)//2
        print(f"{d:2d}  {depth:2d}    {log_rank:2d}/{d+1:<2d}    {mixed_rank:2d}/{target:<2d}")
        if log_rank != d+1 or mixed_rank != target:
            raise RuntimeError(f"Rank check failed at d={d}")
    print("Full ranks in both tests for each radius from 1 through 12.")


if __name__ == "__main__":
    main()
