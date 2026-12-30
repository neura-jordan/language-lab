"""Build full-residue directed graphs for the separate first-descent calculation."""
from collections import defaultdict
from pathlib import Path
from subprocess import run
import os,sys
h=178;Z=1<<178;M=1<<h
def diagram():
 # Reachable directed graph. The last coordinate is the number of
 # additional odds initially allowed, truncated at two after a zero.
 nodes={(0,0,2):0}; child=defaultdict(list); routes=[1]; backward=defaultdict(list)
 inv=[1]
 for i in range(h):
  v=inv[-1]
  while v%3:v+=M
  inv.append(v//3)
  assert 3*inv[-1]%M==inv[-2]
 for i in range(h):
  for (j,a,credit),v in list(nodes.items()):
   if j!=i:continue
   for bit in range(credit>=1,-1,-1):
    if 3**(a+bit)<=2**(j+1):continue
    index=(j+1,a+bit,credit-1 if bit else 2)
    if index not in nodes:
     nodes[index]=len(nodes);routes.append(0)
    u=nodes[index];routes[u]+=routes[v]
    key=((-bit*inv[a+bit]*(1<<j))%M)
    child[v].append((u,key));backward[u].append((v,key))
 tails=[0]*len(nodes)
 for (j,a,t),v in reversed(nodes.items()):
  tails[v]=1 if j==h else sum(tails[u] for u,k in child[v])
 cuts=[]
 for v in range(len(nodes)):
  for u,k in child[v]:
   if tails[v]>33554432>=tails[u]>0:cuts.append((v,u,k,routes[v],tails[u]))
 assert sum(a*b for _,_,_,a,b in cuts)==tails[0]
 # Eliminate states with only one continuation when writing the walk.
 def collapse(u,key,edges):
  while len(edges[u])==1:
   u,k=edges[u][0];key+=k
  return (u,key%Z)
 ids=list(nodes)
 print("cross heads",min(ids[u][0] for v,u,k,a,b in cuts),"prefix count",sum(a for v,u,k,a,b in cuts),"suffix count",sum(b for v,u,k,a,b in cuts))
 def strings(out):
  print(len(nodes),len(cuts),file=out)
  for edges in (backward,child):
   for v in range(len(nodes)):
    e=[collapse(u,key,edges) for u,key in edges[v] if edges is backward or tails[u]]
    print(len(e),*(w for i,q in e for w in (i,q>>128,(q>>64)%2**64,q%2**64)),file=out)
  for i,j,k,u,v in cuts:print(i,j,k>>128,(k>>64)%2**64,k%2**64,u,v,file=out)
 with open('graph.tmp','w') as out:strings(out)
 print("N",tails[0],"groups",len(cuts),"max route",max(routes))
 return cuts

if __name__=='__main__':
 cuts=diagram()
 k=int(sys.argv[1]) if len(sys.argv)>1 else 4
 cost=[0]*k;groups=[[] for _ in range(k)]
 for i in sorted(range(len(cuts)),key=lambda i:-sum(cuts[i][-2:])):
  a,b=cuts[i][-2:]
  j=cost.index(min(cost));cost[j]+=a+1.2*b
  groups[j].append(i)
 print(cost)
 for j,g in enumerate(groups):Path('job%d'%j).write_text(' '.join(map(str,g)))
