"""Independent regrade of transfer and reversal. All compared policies share queries."""
import csv, math
from pathlib import Path
import numpy as np
from records import read
a=read('online','stream')
assert a.shape==(1200000,107)
b=a.view('int8')
assert (a[:,95:99]==[144,44,14,18]).all()
assert (abs(b[:,99:105])>=1).all() and (abs(b[:,99:105])<=36).all()
assert (a[:,105]<15).all()
assert (a[:1000000,65]%2==1).all() and (a[1000000:,65]%2==0).all()
assert (np.gcd(abs(b[:,64]),a[:,65])==1).all()
target=b[:,59:66].copy()
target[:,0]=np.take([17,18,21,22,43],np.arange(len(a))%5)
outer=(a[:,0]==a[:,59])&~a[:,1:59].any(axis=1)
assert (a[:,73]==0).all()
assert (a[:,[81,89]]<32).all()
mass=a[:,90]+256*a[:,91].astype('int32')
chi=a[:,92]+256*a[:,93].astype('int32')
flag=a[:,94].astype(bool)
assert (mass[flag]>=9500).all() and (chi[flag]<=4000).all()
assert not ((mass[~flag]>9500)&(chi[~flag]<4000)).any()
hist=np.zeros((120,65),int)
np.add.at(hist,(np.arange(len(flag))[flag]//10000,a[flag,72]),1)
with open('stream/distribution.csv') as file:
    lines=list(csv.reader(file))[1:]
assert len(lines)==120*63 and all(hist[i,d]==n for i,d,n in (map(int,z) for z in lines))
same=outer[:,None]&np.column_stack([(b[:,j:j+7]==target).all(1) for j in [66,74,82]])
assert np.array_equal(same[:20000,0],same[:20000,1]) and np.array_equal(same[:20000,0],same[:20000,2])
for j in [74,82]:
    assert (a[:20000,j+7]==0).all()
    # At every change in winner the new denominator must have strictly
    # greater prior weight than the unweighted first choice.
    nf=np.array([2*sum(math.gcd(i,d)==1 for i in range(1,d)) for d in range(65)])
    for i in range(2,120):
        prev=0 if j==74 else i-2
        counts=hist[prev:prev+2].sum(0)+1
        rows=a[i*10000:(i+1)*10000]
        take=rows[:,j+7]!=0
        u=rows[take,72];v=rows[take,j+6]
        assert (counts[u]*nf[v]<=counts[v]*nf[u]).all()
log=Path('stream/online.log').read_text().split()
assert float(log[3])<500 and abs(float(log[3])-float(log[2])-225)<.001
assert list(map(int,log[4:]))==list(same.reshape(120,10000,3)[:100].sum((0,1)))+list(same[1000000:].sum(0))
def sections():
    for k,low,hi in [('new million',0,1000000),('warmup',0,20000),('after warmup',20000,1000000),('shift',1000000,1200000),('shift 1',1000000,1010000),('shift 2',1010000,1020000),('shift settled',1020000,1200000)]:
        yield k,slice(low,hi)
    for j in range(5):
        yield 'new family '+str(j),slice(j,1000000,5)
        yield 'shift family '+str(j),slice(j+1000000,1200000,5)
    for j in range(120):yield 'block '+str(j),slice(j*10000,(j+1)*10000)
with open('StreamXII.csv','w',newline='') as f:
    out=csv.writer(f)
    out.writerow('segment method n exact percentage win_vs_flat loss_vs_flat difference_pp low_95 high_95'.split())
    for name,idx in sections():
        rows=same[idx]
        n=len(rows)
        for k,method in enumerate(['flat','frozen','rolling']):
            won=int(rows[:,k].sum());x=int((rows[:,k]&~rows[:,0]).sum());y=int((~rows[:,k]&rows[:,0]).sum())
            delta=(x-y)/n
            s=math.sqrt(((x+y)/n-delta**2)/(n-1))
            out.writerow([name,method,n,won,round(won*100/n,6),x,y,*[round(u*100,6) for u in [delta,delta-1.96*s,delta+1.96*s]]])
        if name in ['new million','shift','shift 1','shift 2','shift settled']:print(name,rows.sum(0),rows.mean(0))
for lo,hi in [(0,2),(0,100),(100,102),(100,120)]:
    p=hist[lo:hi]
    print('blocks',lo,hi,'high confidence',p.sum(),'odd',p[:,1::2].sum(),'even',p[:,::2].sum())
