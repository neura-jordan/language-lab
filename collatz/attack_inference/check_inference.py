"""Exact checks for the original and strengthened conditional cycle bounds.
Run with python3 -B check_inference.py. Requires only the standard library.
No large trajectory or first-event calculation is performed here.
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without -O so the comparisons are checked.")

B = 2**154
R = F(999, 1000)
D = R * (1 + F(1, 3*B))
w = 1 - F(8, 9)*R**3
assert 0 < D < 1 and (2*R)**2 > 3 and 0 < w < 1


def word_counts(h):
    # Z[n][a] counts the empty word or a word ending in a zero.
    # Append one of 0, 10, 110. The only possible new violation is at zero.
    Z = [{0: 1}]
    for n in range(1, h+1):
        row = {}
        for r in range(min(n, 3)):
            for a, count in Z[n-1-r].items():
                if 3**(a+r) * 500**n > 999**n:
                    row[a+r] = row.get(a+r, 0) + count
        Z.append(row)
    # Append a final run of zero, one or two ones.
    return [sum(sum(Z[n-r].values()) for r in range(min(n+1, 3)))
            for n in range(h+1)]


N = word_counts(178)
assert N[:4] == [1, 1, 1, 1]
assert N[154:159] == [167894637019114, 237615175545584, 261710356788380,
                       504847155189302, 605605134024527]
z = F(1,2)
tail = (1+z+z*z)/(1-z-z*z-z**3)
assert tail == 14
original = w/(1-D) * (sum(F(N[k],2**k) for k in range(154,158))
                       + tail*F(N[158],2**158))
assert original < F(4709,10**33)


def cumulative_bound(m, h):
    # c_k is the number of positive contributors in [B, B+2**k).
    # u_k bounds 1/x on the portion first entering this interval at k.
    def u(k):
        return F(1, B if k == m else B+2**(k-1))
    upper = sum((u(k)-u(k+1))*N[k] for k in range(m,h))
    upper += tail*F(N[h],2**h)
    return w/(1-D)*upper


total_A = cumulative_bound(140,178)
odd_H = total_A/(1+2*D/3)
assert total_A < F(1397,10**33)
assert odd_H < F(84,10**32)
# A shorter variant also works if only 16 cumulative counts are desired.
assert cumulative_bound(154,170)/(1+2*D/3) < F(88,10**32)


def log_interval(z):
    # Enclose log((1+z)/(1-z)) using 55 positive terms and a geometric tail.
    lo = 2*sum(z**i/i for i in range(1,111,2))
    return lo, lo + 2*z**111/(111*(1-z*z))


# log(2) = log(4/3) + log(3/2), log(3) = log(4/3) + 2 log(3/2).
xlo, xhi = log_interval(F(1,7))
ylo, yhi = log_interval(F(1,5))


def three_lambda(pair):
    p, q = pair
    assert p > 0 and q > 0
    return (3*(p*(xlo+ylo)-q*(xhi+2*yhi)),
            3*(p*(xhi+yhi)-q*(xlo+2*ylo)))


def check_pair(U,V,cap,floor):
    assert U[0]*V[1] - U[1]*V[0] == 1
    assert three_lambda(U)[0] > floor > cap
    assert three_lambda(V)[1] < 0
    return U[1]+V[1]


U = (139694794708741478486001936819, 88137602400801597322430002552)
V = (459667665405124146032685965339, 290018006858822128380673693491)
W = tuple(u+v for u,v in zip(U,V))
Y = tuple(5*t+v for t,v in zip(W,V))
q0 = check_pair(U,V,original,F(5718,10**33))


def shift(n):
    return tuple(t+n*y for t,y in zip(W,Y))


q1 = check_pair(shift(1),Y,odd_H,F(886,10**33))
assert q0 == 378155609259623725703103696043
assert q1 == 4739747715573505239495488043455


def ceiling_scaled(value):
    # Outward rounding, units of 10**(-36).
    return -((-value*10**36)//1)


# Additional checks. Weights are integers in units of 1/scale.
def weight_counts(h, R):
    p, q = (2*R).as_integer_ratio()
    scale = (3*q)**h
    W = [scale]
    states = {(0,0,scale):1}
    for j in range(1,h+1):
        row = {}
        powers = {}
        p0 = p**j * q**(h-j)
        for (a,r,w0),count in states.items():
            for b in range(1 if r == 2 else 2):
                aa = a+b
                if aa not in powers:
                    powers[aa] = scale - p0 * 3**(h-aa)
                weight = min(w0,powers[aa])
                if weight > 0:
                    key = (aa, r+1 if b else 0, weight)
                    row[key] = row.get(key,0) + count
        states = row
        W.append(sum(w0*count for (a,r,w0),count in states.items()))
    return [F(total,scale) for total in W]


def weighted_bound(R):
    m,h = 140,178
    D = R*(1+F(1,3*B))
    assert 0 < D < 1 and (2*R)**2 > 3
    weights = weight_counts(h,R)
    def u(k):
        return F(1, B if k == m else B+2**(k-1))
    cap = sum((u(k)-u(k+1))*weights[k] for k in range(m,h))
    cap += tail*weights[h]/2**h
    cap /= 1-D
    a = 4*R**2/3-1
    beta = 4*D**2-2*D
    gamma = (2*beta-6*a)/5
    assert beta > 0 and 0 < gamma < 2*D*a
    assert a+5*gamma/6-beta/3 == 0
    c = 1+(2*D+beta/2-gamma)/3
    assert c > F(1864,1000)
    return cap, cap/c


weighted_A, weighted_O = weighted_bound(F(998837,10**6))
assert weighted_A < F(1002940,10**36)
assert weighted_O < F(537938,10**36)
q2 = check_pair(shift(7),Y,weighted_O,F(541,10**33))
assert q2 == 17824524034515149780872641085691

for label,lower,upper in [('Original',q0,original),('Cumulative',q1,odd_H),
                          ('Weighted',q2,weighted_O)]:
    print(label, 'q >=', lower, 'with 3 Lambda <=', ceiling_scaled(upper), '* 10^-36')
print('All exact checks passed, assuming the minimum is at least 2^154.')
