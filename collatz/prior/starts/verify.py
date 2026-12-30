"""Check both sets of output files, integer inequalities and explicit witness trajectories.
Use python3 -B verify.py. No C++ or nonstandard dependencies are needed for the short check.
"""
from pathlib import Path
from collections import defaultdict
import csv,sys
from prep import diagram
from blocks import build
if not __debug__:raise RuntimeError('enable assertions')
h=178;B=65536;L=1<<154;U=1<<64
def event(x):
 y=x
 for j in range(1025):
  if y<x or y%8==7:return j,y
  y=(3*y+1)//2 if y%2 else y//2
 raise ArithmeticError(x)
def barrier():
 assert 178==h
 a=0;D={(0,0):1}
 for i in range(1,h+1):
  while 3**a<(1<<i):a+=1
  assert 3**(a-1)*(3*B+1)**i<(6*B)**i
  W=defaultdict(int)
  for (r,k),n in D.items():
   if r>=a:W[r,0]+=n
   if r+1>=a and k<2:W[r+1,k+1]+=n
  D=W
 return sum(D.values())
def rows(stem,cuts,N):
 hist=defaultdict(lambda:[0]*4);rs=[]
 for j in range(4 if stem=='rows' else 3):
  for l in Path(f'{stem}{j}.log').read_text().splitlines():
   r=list(map(int,l.split()))
   if r[0]!=-1:rs.append(r);continue
   _,b,t,k,n,lo,mid,hi=r
   assert 1<=b<=154 and 176<=t<=1024 and k in (0,1) and n>0
   v=hist[b,t,k];v[0]+=n
   for d,a in enumerate([lo,mid,hi],1):
    assert 0<=a<U
    v[d]=(v[d]+a)%U
 rs.sort()
 assert [r[0] for r in rs]==list(range(len(cuts))) and sum(t[1]*t[2] for t in rs)==N
 for c,t in zip(cuts,rs):
  i,a,b,n,m,d,j=t[:7]
  assert (a,b)==c[-2:] and n==m+d and 0<=n<=a*b and min(m,d)>=0
  if stem=='rows' and n:
   x=t[7]*U+t[8];w=t[9]*U+t[10]
   assert 1<x<=w<L and event(w)[0]==j and 176<=event(x)[0]<=j
   for u in (x,w):
    t0,f=event(u)
    assert hist[u.bit_length(),t0,int(f>=u)][0]>0
 z=[sum(t[i] for t in rs) for i in (3,4,5)]+[max(t[6] for t in rs)]+[sum(t[i] for t in rs)%U for i in (-2,-1)]
 assert z[0]==sum(v[0] for v in hist.values()) and z[1]==sum(v[0] for k,v in hist.items() if k[2])
 assert z[3]==max(k[1] for k in hist)
 assert z[4:]==[sum(a[i] for a in hist.values())%U for i in (1,2)]
 print(stem,'groups',len(rs),'cases, marks, descents, longest, low and middle sums',z)
 return hist,z
def small():
 # Check event coverage on an exactly enumerable small interval, using
 # direct independent lifting on complete parity words with no graph.
 k=24;L0=1<<20
 def sweep(x,y,t,last,n):
  if t==k:
   if B<=x<L0:yield x
   return
  for d in (0,1):
   if last+d>2 or 3**(n+d)<=2**(t+1):continue
   z=y;u=x
   if y%2!=d:z+=3**n;u+=1<<t
   if u>=L0:continue
   yield from sweep(u,(3*z+1)//2 if d else z//2,t+1,(last+1)*d,n+d)
 residues=set(sweep(0,0,0,0,0))
 direct={x for x in range(B,L0) if event(x)[0]>=k-2}
 # The last two possible starts of 111 are unresolved by k bits.
 # Require no descent through k, plus no mark before k-2.
 def ok(x):
  y=x
  for t in range(k):
   if t<k-2 and y%8==7:return False
   y=(3*y+1)//2 if y%2 else y//2
   if y<x:return False
  return True
 assert residues=={x for x in direct if ok(x)}
 print('Direct toy interval',B,L0,'at h=24, candidates',len(residues))
def main():
 assert max(event(x)[0] for x in range(2,B))==18
 small()
 N=barrier()
 assert N==30536642251142347
 c=diagram();d=build(1<<25)[0]
 assert len(c)==65 and len(d)==69
 h1,a=rows('rows',c,N);h2,b=rows('replica',d,N)
 assert h1==h2 and len(h1)==1062 and a==b and a[:4]==[1820181220,671396723,1148784497,227]
 x=18036704979179144096564266446334569840667262971
 j,y=event(x)
 assert x<L and j==227 and y==14147757621639963985471596756285867968416817537
 print('witness',x,'at',j,'result',y,'below start')
 print('Both full calculations agree in',len(h1),'bins')
 with open('bins.csv','w') as f:
  out=csv.writer(f);out.writerow('bits time mark_first count low_sum_mod_2pow64 mid_sum_mod_2pow64 high_sum_mod_2pow64'.split())
  for k,v in sorted(h1.items()):out.writerow([*k,*v])
 for b in [129,148,149,150,151,152,153,154]:
  tail=[(k[1],v[0]) for k,v in h1.items() if k[0]<=b]
  print('below 2^',b,sum(n for t,n in tail),max(t for t,n in tail))
if __name__=='__main__':main()
