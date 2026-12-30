"""Independent 19-step estimate and full 188-step check.
Run python3 -B check_lift.py --full to compute the root from scratch.
Without --full, read the saved output. Compilation uses a temporary directory.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import re
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")

B, W = 2**154, 2**48
C = 1+F(1,3*B)
R = F(998837,10**6)
D = R*C


def envelope(d):
    # Check all possible odd counts for a segment of |d| steps.
    ratios = [F(2**abs(d), 3**a) for a in range(abs(d)+1)]
    if d < 0:
        ratios = [1/t for t in ratios]
    return max(t for t in ratios if t <= 1)


U = {d:envelope(d) for d in range(-18,19)}
block = [sum(U[i-j] for i in range(19)) for j in range(19)]
assert max(block) == F(3130233,262144)
factor = F(3,4)*max(block)/(19*R**18)
assert F(481328,10**6) < factor < F(481329,10**6)


def ceiling(n,d):
    return (n+d-1)//d


def independent_root(par,mod,bits,h,m):
    """Top-down recursion on reachable states, using no row or graph indexing."""
    P = 2**par
    assert B % P == 0
    def step(x):
        return (3*x+1)//2 if x%2 else x//2

    @lru_cache(None)
    def cap(i,a):
        ratio = (2*R)**i / 3**a
        return W - (W*ratio.numerator)//ratio.denominator

    @lru_cache(None)
    def solve(i,a,run,weight,residue,rem,e):
        if i == h:
            term = ceiling(B*weight,B+e) if mod==1 or rem else 0
            return term+ceiling(14*weight*B,2**h)
        candidates = []
        for base in [residue,residue+P]:
            together = 0
            for upper in (False, True):
                y = base + (3**a if upper else 0)
                odd = y%2
                trailing = run+1 if odd else 0
                bound = min(weight,cap(i+1,a+odd))
                if bound<=0 or trailing==3:
                    continue
                x = e + upper*2**i
                if upper:
                    # Round by zeroing low bits directly.
                    x = (x >> (i-bits)) << (i-bits) if i>=m else 0
                new_rem = (rem+upper*2**i)%mod
                together += solve(i+1,a+odd,trailing,bound,step(y)%P,new_rem,x)
            candidates.append(together)
        return max(candidates)

    out = solve(0,0,0,W,0,B%mod,0)
    solve.cache_clear()
    return out


def check_code(folder):
    folder = Path(folder).resolve()
    with tempfile.TemporaryDirectory() as wd:
        subprocess.run(['g++','-O1','-std=c++17',str(folder/'lift.cpp'),'-o','lift'],
                       cwd=wd, check=True)
        for config in [(1,1,0,154,153),(2,3,1,155,153),(3,1,2,156,152)]:
            expected = independent_root(*config)
            output = subprocess.check_output([sys.executable,'-B',str(folder/'lift.py'),
                                              *map(str,config)],cwd=wd,text=True)
            root = int(re.search(r'\broot (\d+)',output).group(1))
            assert root == expected,(config,root,expected)
            print(config, 'agreed at',root)


def independent_profiles(h):
    # End blocks with a zero. Slack increases through a run of ones.
    # At lengths >= 3, the first zero gives lower slack than the first
    # one even for initial 110 because (2R)^2 > 3.
    assert (2*R)**2 > 3
    blocks = [{(0,W):1}]
    p,q = (2*R).as_integer_ratio()
    rows = {}
    for j in range(1,h+1):
        floors = {}
        row = {}
        for r in range(min(j,3)):
            for (a,old),count in blocks[j-1-r].items():
                new = a+r
                if new not in floors:
                    floors[new] = W - (W*p**j)//(q**j*3**new)
                w = min(old,floors[new])
                if w>0:
                    row[new,w] = row.get((new,w),0)+count
        blocks.append(row)
        if j >= 3:
            count = sum(sum(t.values()) for t in blocks[-3:])
            weight = sum(w*v for t in blocks[-3:] for (a,w),v in t.items())
            rows[j] = count,weight
    return rows


def check_lattice(cap, X, expected):
    Y = (3456479965974452268626125476129,2180796053156940756896192173706)
    assert X[0]*Y[1] - X[1]*Y[0] == 1 and X[1]+Y[1]==expected

    def log_bounds(z):
        lo=2*sum(z**i/i for i in range(1,111,2))
        return lo,lo+2*z**111/(111*(1-z*z))
    a,b=log_bounds(F(1,7))
    c,d=log_bounds(F(1,5))
    # Enclose logs via log(4/3) and log(3/2).
    lo=3*(X[0]*(a+c)-X[1]*(b+2*d))
    hi=3*(Y[0]*(b+d)-Y[1]*(a+2*c))
    assert hi < 0 < cap < lo
    print("Scaled upper, lower(X), upper(Y)", -(-10**41*cap//1),
          10**41*lo//1, -(-10**41*hi//1), "q >=",expected)


def get_root(full):
    folder = Path(__file__).resolve().parent
    if full:
        with tempfile.TemporaryDirectory() as wd:
            subprocess.run(['g++','-O3','-std=c++17',str(folder/'confirm_188.cpp'),
                            '-lgmpxx','-lgmp','-o','confirm'],cwd=wd,check=True)
            text = subprocess.check_output(['./confirm'],cwd=wd,text=True)
    else:
        text = (folder/'confirm_188.log').read_text()
    def field(label):
        return int(re.search(r'^'+label+r' (\d+)$',text,re.M).group(1))
    print('Recomputed' if full else 'Recorded', 'root', field('root'))
    return field('positive words'),field('root')


def check_bounds(full):
    h,m=204,110
    rows=independent_profiles(h)
    def u(k):
        return F(1,B if k==m else B+2**(k-1))
    s=sum((u(k)-u(k+1))*rows[k][1] for k in range(m,h))
    weighted=(s+F(14*rows[h][1],2**h))*factor/(W*(1-D))
    assert -(-10**41*weighted//1)==48266580681
    check_lattice(weighted,(28251202187909483773527691711190,17824524034515149780872641085691),
                  20005320087672090537768833259397)

    n,root=get_root(full)
    assert n==rows[188][0]==904832935058985047
    assert (n*(W+ceiling(14*B*W,2**188))).bit_length()==108
    cap=F(root,B*W)*factor/(1-D)
    assert -(-10**41*cap//1)==12818674256
    check_lattice(cap,(48990081983756197385284444567964,30909300353456794322249794127927),
                  33090096406613735079145986301633)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    parser.add_argument('folder',nargs='?',help='Also test a separate driver on three small cases.')
    args=parser.parse_args()
    print('Exact 19-step envelope sum',max(block))
    check_bounds(args.full)
    if args.folder:
        check_code(args.folder)
