"""Pure Python bit-by-bit check of the fast 11-bit-block indexing and event map."""
from functools import lru_cache
from pathlib import Path
import random,csv,subprocess,sys,struct
H=154
@lru_cache(None)
def count(i,a,run):
    if run>=3 or (i and 3**a<=2**i):return 0
    if i==H:return 1
    return count(i+1,a,0)+count(i+1,a+1,run+1)
size=count(0,0,0)
assert size==102189625021179
def unrank(r):
    x=y=a=t=0
    for i in range(H):
        n=count(i+1,a,0)
        b=int(r>=n)
        if b:r-=n
        if y%2!=b:x+=1<<i;y+=3**a
        y=(3*y+1)//2 if b else y//2
        a+=b;t=t+1 if b else 0
        assert count(i+1,a,t)>r>=0
    return x
def rank(x):
    assert 0<=x<1<<H
    r=a=t=0
    for i in range(H):
        if x%2:
            r+=count(i+1,a,0);a+=1;t+=1;x=3*x+1
        else:t=0
        x//=2
        assert count(i+1,a,t)
    return r
def event(x):
    y=x
    for j in range(228):
        if y<x or y%8==7:return j,int(y>=x)
        y=(3*y+1)//2 if y%2 else y//2
    raise ValueError(x)
def limbs(x):return tuple((x>>i)%(1<<64) for i in (0,64,128))
def code(x,j,v):return (rank(x)<<7)+2*(j-176)+v
quartet=[9400598063513805768365106977361867283731471355,8728972494719737347244963908499219997369457659,
         7785633329048023453598925698835260948360092667,10343937229185519662011145187025826332740836347]
def sums(A):return tuple(sum(k)%(1<<64) for k in zip(*(limbs(x) for x in A)))
def fromfile(codes):
    # Independent reader of selected compacted buckets. Verify the full
    # contents of each visited bucket, plus presence of each requested key.
    from collections import defaultdict
    groups=defaultdict(set)
    for code in codes:groups[code>>44].add(code)
    counts={int(x[0]):int(x[1]) for x in map(str.split,Path('saved.log').read_text().splitlines()[:-1])}
    for k,want in groups.items():
        path=Path('work')/f'{k}.rice'
        data=path.read_bytes()+bytes(8)
        end=struct.unpack_from('<Q',data)[0]
        prev=k<<44;i=0;n=0;prior=-1
        while i<end:
            bits=struct.unpack_from('<Q',data,8+i//8)[0]>>(i%8)
            carry=0
            while not bits:
                i+=56;carry+=56;assert i<end
                bits=struct.unpack_from('<Q',data,8+i//8)[0]>>(i%8)
            zeros=(bits & -bits).bit_length()-1
            i+=zeros+1
            tail=bits>>(zeros+1) if zeros<=31 else struct.unpack_from('<Q',data,8+i//8)[0]>>(i%8)
            i+=23
            prev+=((carry+zeros)<<23)+(tail&8388607)
            assert prev>>7>prior and prev>>44==k and prev%128<104
            prior=prev>>7;want.discard(prev);n+=1
        assert i==end and n==counts[k] and not want
        print('independently decoded',k,n,flush=True)
if __name__=='__main__':
    assert sums(quartet[:2])==sums(quartet[2:])
    assert all(event(x)==(181,0) for x in quartet)
    P=[code(x,181,0) for x in quartet];assert len(set(P))==4
    witness=18036704979179144096564266446334569840667262971
    assert event(witness)==(227,0)
    print('prefix count',size,'buckets',((size-1)>>37)+1)
    print('equal limb sums',*sums(quartet[:2]))
    print('distinct codes',*P)
    print('witness code',code(witness,227,0))
    if '--files' in sys.argv:
        fromfile(P+[code(witness,227,0)]);sys.exit()
    test=[]
    rng=random.Random(512004)
    ranks={0,1,size-2,size-1}
    for k in range(1,(size-1)//(1<<37)+1):ranks.update([k*(1<<37)-1,k*(1<<37)])
    print('endpoint and seam trials',len(ranks))
    ranks.update(rng.sample(range(size),20000))
    for i,r in enumerate(sorted(ranks)):
        x=unrank(r);assert rank(x)==r
        test.append((x,176+(i//2)%52,i%2))
    unique=0
    with open('bins.csv') as f:
        for row in list(csv.reader(f))[1:]:
            bits,j,v,n,l,m,h=map(int,row)
            if n==1:
                x=l+(m<<64)+(h<<128)
                assert x.bit_length()==bits and event(x)==(j,v)
                test.append((x,j,v));unique+=1
    print('singleton events',unique)
    for x in quartet:test.append((x,*event(x)))
    inp=''.join(' '.join(map(str,limbs(x)+(j,v)))+'\n' for x,j,v in test)
    out=subprocess.run(['./codec_test'],text=True,input=inp,stdout=subprocess.PIPE,check=True)
    assert [int(x) for x in out.stdout.split()]==[code(*row) for row in test]
    print('C++ / Python equality checks',len(test))
