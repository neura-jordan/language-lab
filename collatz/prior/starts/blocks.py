"""Separately enumerate zero-ended blocks via a new graph and a different choice of cuts."""
from functools import cache
from collections import defaultdict,Counter
import sys
from pathlib import Path
h=178;M=1<<h
@cache
def graph(i,a):
 out=[]
 if i==h:return out
 for r in range(3):
  j=min(i+r+1,h)
  if i+r>h or 3**(a+r)<=1<<j:continue
  # For r consecutive odd inputs, T^r(x) + 1 = (3/2)^r (x + 1).
  c=((1<<i)*((1<<r)*pow(3,-a-r,M)-pow(3,-a,M)))%M
  out.append(((j,a+r),c))
 return out
@cache
def suffix(v):
 if v[0]==h:return 1
 return sum(suffix(u) for u,b in graph(*v))
def build(cap):
 root=(0,0);N=suffix(root)
 pref=Counter({root:1});rev=defaultdict(list)
 alive={root:0}
 for i in range(h):
  for v in list(alive):
   if v[0]!=i:continue
   for u,k in graph(*v):
    if not suffix(u):continue
    if u not in alive:alive[u]=len(alive)
    pref[u]+=pref[v];rev[u].append((v,k))
 edge=[]
 for v in alive:
  for u,k in graph(*v):
   if suffix(v)>cap>=suffix(u)>0:
    assert u[0]>=64
    edge.append((v,u,k,pref[v],suffix(u)))
 assert sum(a*b for v,u,k,a,b in edge)==N
 print(N,cap,len(edge),sum(t[3] for t in edge),sum(t[4] for t in edge),max(t[3] for t in edge),max(t[4] for t in edge))
 return edge,alive,rev
def split(x):return x//(1<<128),x>>64&((1<<64)-1),x%2**64
if __name__=='__main__':
 cap=1<<int(sys.argv[1]);p=int(sys.argv[2])
 edges,alive,rev=build(cap)
 with open('blocks.tmp','w') as f:
  print(len(alive),len(edges),file=f)
  for v in alive:
   for g in [rev[v],[(u,k) for u,k in graph(*v) if u in alive]]:
    print(len(g),*(x for u,k in g for x in (alive[u],*split(k))),file=f)
  for v,u,k,a,b in edges:print(alive[v],alive[u],*split(k),a,b,file=f)
 groups=[[] for i in range(p)];cost=[0]*p
 for i in sorted(range(len(edges)),key=lambda i:-sum(edges[i][3:])):
  j=cost.index(min(cost));groups[j].append(i);cost[j]+=sum(edges[i][3:])
 for i in range(p):Path('set%d'%i).write_text(' '.join(map(str,groups[i])))
