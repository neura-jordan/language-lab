"""Reconcile recorded logs and verify sample trajectories without large scratch files."""
from pathlib import Path
from collections import defaultdict
from check_codec import event,rank,unrank
import csv
L=1820181220;N=30536642251142347
def lines(file):return Path(file).read_text().splitlines()
def totals(matrix):
    d=defaultdict(lambda:[0]*4)
    for row in matrix:
        b,j,m,n,lo,mid,hi=map(int,row)
        assert 124<=b<=154 and 176<=j<=227 and m in (0,1) and n>0
        r=d[b,j,m];r[0]+=n
        for i,k in enumerate([lo,mid,hi],1):r[i]=(r[i]+k)%(2**64)
    return dict(d)
ref=totals(list(csv.reader(lines('bins.csv')))[1:])
assert len(ref)==1062 and sum(x[0] for x in ref.values())==L
for m in [0,1]:
    print(('descent','mark')[m],sum(v[0] for (b,j,r),v in ref.items() if r==m))
A=lines('first.log')
assert A[-1]=='done words 30536642251142347 left 1161180496 hits 1820181220'
arows=[a.split() for a in A if a.startswith('group ')]
assert [int(row[1]) for row in arows]==list(range(1,68))
def number(x,label):return int(x[x.index(label)+1])
assert sum(number(x,'hits') for x in arows)==L
assert number(arows[-1],'words')==N
assert sum(int(x[x.index('lists')+1])*int(x[x.index('lists')+2]) for x in arows)==N
assert totals([x.split()[1:] for x in A if x.startswith('bin ')])==ref
late=[x.split() for x in A if x.startswith('late ')]
assert len(late)==1
wit=18036704979179144096564266446334569840667262971
assert late[0][1:3]==['227','0'] and int(late[0][3],16)==wit
assert event(wit)==(227,0)
path=[wit]
for _ in range(227):
    y=path[-1];path.append((3*y+1)//2 if y%2 else y//2)
assert path[-1]==int(late[0][4],16)
assert unrank(rank(wit))==wit
print('witness',wit,'to',path[-1])
print('smallest state, steps 1 to 226',min(path[1:-1]))
print('largest state, steps 0 to 227',max(path))
if Path('witness.csv').is_file():
    assert list(csv.reader(lines('witness.csv')))[1:]==[[str(i),str(y),str(y%8),str(int(y<wit))] for i,y in enumerate(path)]
else:
    with open('witness.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['step','state','remainder_mod_8','below_start'])
        for i,y in enumerate(path):w.writerow([i,y,y%8,int(y<wit)])
def buckets(name,what):
    data=lines(name);assert data[-1].startswith(what+' 1820181220 groups 744 ')
    counts=[tuple(map(int,row.split())) for row in data[:-1]]
    assert [k for k,_ in counts]==list(range(744))
    assert sum(n for k,n in counts)==L
    return counts
saved=buckets('saved.log','encoded')
readback=[row.split() for row in lines('readback.log') if row.startswith('independently decoded')]
assert len(readback)==3
assert all(int(x[3])==saved[int(x[2])][1] for x in readback)
print('decoded independently',sum(int(x[3]) for x in readback))
raw=[];details={}
for j in range(6):
    jobs=set(map(int,Path(f'job{j}').read_text().split()))
    for row in lines(f'bit{j}.log'):
        v=list(map(int,row.split()))
        if v[0]==-1:raw.append(v[1:]);continue
        i,a,b,n,m,d,t,x,y,z,q,u,r=v
        assert i not in details and i in jobs
        jobs.remove(i)
        assert m+d==n and n>=0
        if n>0:
            assert event((z<<64)+q)[0]==t
        details[i]=v
    assert not jobs
assert set(details)==set(range(65))
root=Path('../prior/starts')
if not root.exists():root=Path('../../src/collatz/starts')
orig={}
for part in range(4):
    for line in lines(root/f'rows{part}.log'):
        row=list(map(int,line.split()))
        if row[0]>=0:
            assert row[0] not in orig
            orig[row[0]]=row
assert details==orig
print('all product summaries match the original run',len(orig))
assert sum(a*b for i,a,b,*v in details.values())==N
assert sum(v[3] for v in details.values())==L
assert sum(v[4] for v in details.values())==671396723
assert max(v[6] for v in details.values())==227
assert totals(raw)==ref
print('matched tables',len(ref),'partitions',len(arows),len(details))
assert saved==buckets('matched.log','matched')
print('same bucket totals',len(saved),'total',L)
print('Logs reconciled. To repeat the record-level test, rerun both enumerations.')
