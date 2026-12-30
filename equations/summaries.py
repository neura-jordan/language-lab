from pathlib import Path
import numpy as np
import csv,sys,gzip,hashlib,json
m=['frozen','blank','solo','permuted','aligned']
labels=['A0','B0','C0','A1','B1','C1','XII']
over=[];pair=[];stats={}; costs=[];sources=[];ops=[]
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(f,rows):
 with open(f,'w') as v:
  c=csv.writer(v);c.writerows(rows)
quick='--quick' in sys.argv
t0=float(Path('results/practice/trace.txt').read_text().split()[3])
for test,n in [('pilot',6000),('blind',1000000),('retention',100000)]:
 d=Path('results')/test
 if quick:
  a=np.frombuffer(gzip.decompress((d/'outcomes.gz').read_bytes()),'uint8').reshape(n,10)
 else:
  a=np.fromfile(d/'outcomes','uint8').reshape(n,10)
  (d/'outcomes.gz').write_bytes(gzip.compress(a.tobytes(),compresslevel=7,mtime=0))
 if test!='retention':
  if quick:
   bd=np.frombuffer(gzip.decompress((d/'bounds.gz').read_bytes()),'<u2')
  else:
   bd=np.fromfile(d/'bounds','<u2')
   (d/'bounds.gz').write_bytes(gzip.compress(bd.tobytes(),compresslevel=7,mtime=0))
  assert len(bd)==n and max(bd)<4096
  possible=(bd>>11)==1
  ids=bd&2047
  assert np.all(a[:,0]==np.arange(n)%6)
 else:
  possible=np.ones(n,bool);assert np.all(a[:,0]==6)
 groups={'all':np.ones(n,bool)}
 if test!='retention':
  groups.update({'practice families':a[:,0]<3,'transfer families':a[:,0]>=3,'expressible':possible})
  for j in range(6):groups[labels[j]]=a[:,0]==j
 else:groups['familiar']=a[:,0]==6
 t=float((d/'trace.txt').read_text().split()[3]);stats[test]={}
 hit,change,reject=[((a[:,k,None]>>np.arange(5))&1)>0 for k in [2,3,4]]
 assert not np.any(hit&reject) and not np.any(hit[~possible])
 assert np.all(hit.sum(axis=1)<=a[:,1]*5)
 for j,arm in enumerate(m):
  budget=[('reference',d)]
  if test!='retention' and j>0:budget.append(('optimized',Path('fast')/test))
  for impl,r in budget:
   tp=ts=0.
   if j>0:
    z=(r/(arm+'.log')).read_text().strip().splitlines()[-1].split();assert z[:2]==['finished',str(n)]
    tp,ts=map(float,z[2:4]);assert list(map(int,z[-2:]))==[int(change[:,j].sum()),int(reject[:,j].sum())]
   tot=225+t+(t0+tp if j else 0)+ts
   costs.append([test,arm,impl,n,round(t,6),round(t0+tp,6) if j else 0,round(ts,6),225,round(tot,6),500,int(tot<=500)])
   if impl=='optimized' and not quick:
    assert h(d/(arm+'.bin'))==h(r/(arm+'.bin'))
    assert h(d/(arm+'.tsv'))==h(r/(arm+'.tsv'))
    assert (d/(arm+'.log')).read_text().splitlines()[:-1]==(r/(arm+'.log')).read_text().splitlines()[:-1]
    print('identical',test,arm,h(d/(arm+'.bin')))
 for group,g in groups.items():
  k=int(g.sum());stat={}
  for j,arm in enumerate(m):
   e=int(hit[g,j].sum());r=int(reject[g,j].sum())
   over.append([test,group,arm,k,e,r,k-r-e,int(change[g,j].sum()),int(a[g,1].sum()),int(possible[g].sum()),round(e*100/k,6),76,144])
   stat[arm]=[e,r]
  for j in [0,1,2,3]:
   w=int((g&hit[:,4]&~hit[:,j]).sum());l=int((g&~hit[:,4]&hit[:,j]).sum())
   pair.append([test,group,m[j],k,w,l,w-l,int((g&hit[:,4]&hit[:,j]).sum()),int((g&~hit[:,4]&~hit[:,j]).sum())])
  strict=(g&(a[:,2]==16)).sum()
  stat['strict']=int(strict);stat['n']=k;stat['achievable']=int(possible[g].sum())
  stat['context']=int(a[g,1].sum());stats[test][group]=stat
  if group not in ['familiar']:print(test,group,k,'possible',stat['achievable'],*[stat[u][0] for u in m],'aligned abstain',stat['aligned'][1],'exclusive',strict)
  if test!='retention' and group in labels:
    nlaw=int(ids[g].max())+1
    def each(inside):
     return np.bincount(ids[g&inside],minlength=nlaw)
    totals=each(g)
    for j,arm in enumerate(m[1:],1):
     good=each(hit[:,j])
     omit=each(reject[:,j])
     for k0 in range(nlaw):
      ops.append([test,group,arm,k0,int(totals[k0]),int(good[k0]),int(omit[k0])])
 if test=='blind':
  masks=a[:,6:].copy().view('<u4').ravel();s=a[:,5]
  for j in range(6):
   g=(a[:,0]==j)&hit[:,4];counts=np.unique(np.stack((masks[g],s[g]),axis=1),axis=0,return_counts=True)
   for (key,src),cases in zip(*counts):
    u=g&(masks==key)&(s==src)
    sources.append([labels[j],key,src,cases,int((u&(a[:,2]==16)).sum()),int((u&~hit[:,1]).sum())])
save('Recovery.csv',[['trial','group','method','n','exact','abstained','incorrect_returned','new_answers','correct_context','expressible','exact_percent','readings','units']]+over)
save('Costs.csv',[['trial','method','implementation','n','measurement_cpu_s','unlabeled_practice_cpu_s','search_cpu_s','historical_charge_s','total_s','cap_s','within_cap']]+costs)
save('Pairs.csv',[['trial','subset','control','n','aligned_only','control_only','net','both','neither']]+pair)
save('Origins.csv',[['family','mask','source','exact','exclusive','missed_by_blank']]+sources)
save('Shapes.csv',[['trial','family','method','law','n','exact','abstain']]+ops)
Path('summary.json').write_text(json.dumps(stats,indent=1))
