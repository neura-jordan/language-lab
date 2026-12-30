"""Exact inputs and verification for a stronger bound using low bits of the current state."""
from weighted import C,B,F,estimate,best,lower,upper
from bisect import bisect_right
import subprocess,io,sys
W=2**48;Q=B*W
def solve(par=6,mod=1,bits=1,h=194,m=144,n=1163,b=19):
    R=1-F(n,10**6);D=C*R
    assert 0<D<1 and mod in (1,3) and 0<par<=14 and 0<=bits<m<h and b<=h and 154<=h
    P=2**par
    layer=[[(0,0,W)]];trans=[];num=den=1
    paths={(0,0,W):1}
    for j in range(1,h+1):
        num*=2*R.numerator;den*=R.denominator
        top={a:W-(W*num)//(den*3**a) for a in range(j+1)}
        now={};edges=[];npaths={}
        for a,r,w in layer[-1]:
            nxt=[]
            for v in range(2):
                z=min(top[a+v],w)
                if z>0 and r+v<3:
                    c=(a+v,(r+1)*v,z)
                    npaths[c]=npaths.get(c,0)+paths[a,r,w]
                    nxt.append(now.setdefault(c,len(now)+1))
                else:nxt.append(0)
            edges.append((*nxt,pow(3,a,2*P)))
        layer.append(list(now));trans.append(edges);paths=npaths
    grids=[[0]]
    for i in range(h):
        g=grids[-1].copy()
        if i>=m:g.extend((1<<i)+(k<<(i-bits)) for k in range(1<<bits))
        grids.append(g)
    out=io.StringIO()
    print(P,mod,h,len(layer[-1]),len(grids[-1]),file=out)
    for a,r,w in layer[-1]:
        A=w*B
        tail=-((-14*A)//(1<<h))
        norm=[-((-A)//(B+e)) for e in grids[-1]]
        assert 0<=max(norm)+tail<2**64
        print(tail,*norm,file=out)
    # A subtree contains no more leaves than the complete positive-weight
    # tree. Both possible lifts preserve the binary partition at every node.
    assert sum(paths.values())*(W+(-(-14*Q//(1<<h))))<2**128
    for i in reversed(range(h)):
        grid=grids[i];prev=grids[i+1]
        idx=[bisect_right(prev,x+(1<<i))-1 for x in grid]
        assert all(prev[k]<=x+(1<<i) for x,k in zip(grid,idx))
        print(len(layer[i]),len(grid),pow(2,i,mod),file=out)
        print(*idx,file=out)
        for e in trans[i]:print(*e,file=out)
    print(B%mod,file=out)
    root=int(subprocess.check_output(['./lift'],input=out.getvalue().encode()))
    S=F(root,Q)/(1-D)
    O=F(3,4)*estimate(b)*S/(D**(b-1))
    U,V,J=best(O)
    print('par mod grid horizon cutoff Rloss block',par,mod,bits,h,m,n,b,'words',sum(paths.values()),'root',root)
    print('sum A',float(S),'3 Lambda',float(O),'q >=',J[1])
    print('U',U,'V',V)
    print('Units 1e-41, upper 3 Lambda, lower for U, upper for V',-(-O*10**41//1),lower(U)*10**41//1,-(-upper(V)*10**41//1),flush=True)
    return root
if __name__=='__main__':solve(*map(int,sys.argv[1:]))
