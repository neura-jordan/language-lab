"""Small transparent arithmetic checks. This does not execute the two joins."""
from collections import defaultdict
import csv
from pathlib import Path
if not __debug__:raise RuntimeError("enable assertions")
def walk(x):
 y=x
 for j in range(228):
  if y<x or y%8==7:return j,y
  y=(3*y+1)//2 if y%2 else y//2
 raise ValueError(x)
x=18036704979179144096564266446334569840667262971
assert x<2**154
assert walk(x)==(227,14147757621639963985471596756285867968416817537)
print('first event',walk(x))
assert max(walk(u)[0] for u in range(2,65536))==18
r={(0,0):1}
for i in range(1,179):
 n=defaultdict(int)
 for (a,b),v in r.items():
  if 3**a>2**i:n[a,0]+=v
  if b<2 and 3**(a+1)>2**i:n[a+1,b+1]+=v
 r=n
 if i==154:assert sum(r.values())==102189625021179
assert sum(r.values())==30536642251142347
print('words',sum(r.values()))
k=0
for j in range(1,228):
 a=0
 while 3**(a+1)<2**j:a+=1
 k=max(k,a*3**a//(3*(2**j-3**a)))
assert k==3326
for u in range(2,k+1):
 p=1;y=u
 for j in range(1,228):
  if y%2:p*=3;y=3*y+1
  y//=2
  assert (p<2**j)==(y<u)
  if y<u:break
print('short starts and integer prefix cap verified',k)
