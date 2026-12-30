"""Independent small searches, numerical walk growth and full-size audit checks."""
import os,sys,subprocess,math,collections,csv
from pathlib import Path
def T(n):return (3*n+1)//2 if n%2 else n//2
def event(x,k):
    y=x
    for _ in range(k):
        if y<x or y%8==7:return False
        y=T(y)
    return True
def accepted(x,h):
    c=1
    for i in range(h):
        if i<=h-3 and x%8==7:return False
        if x%2:c*=3
        if c<=2**(i+1):return False
        x=T(x)
    return True
def read(n,d):
    st=subprocess.run(['./carry',str(n),str(d)],text=True,check=True,capture_output=True,env=dict(os.environ,OMP_NUM_THREADS='1')).stdout
    return int(st.strip().split(',')[-1])
def grid():
    for d in [6,9,12,15,18,20,22]:
        for h in [d+1,d+2,d+4]:
            a=sum(accepted(x,h) for x in range(2,1<<d));b=read(h,d)
            assert a==b,(d,h,a,b)
            print('small',d,h,a,b,flush=True)
def growth():
    a=math.log(2)/math.log(3);mu=a/(1-a)
    w=(mu-1+math.sqrt((mu-1)**2+4*mu*(2-mu)))/(2*(2-mu))
    l=(1+w+w*w)**(1-a)*w**(-a)
    print('alpha,mu,w,lambda,log2(lambda)',a,mu,w,l,math.log2(l))
    stat={(0,0):1};p=1;amin=0
    with open('growth.csv','w') as f:
        wr=csv.writer(f);wr.writerow(['n','strict_prefix_words','ending_in_zero','rescaled_total','actual_late_starts'])
        for i in range(1,1001):
            while p<=(1<<i):p*=3;amin+=1
            nxt=collections.Counter()
            for (a,t),c in stat.items():
                if a>=amin:nxt[(a,0)]+=c
                if t!=2 and a+1>=amin:nxt[(a+1,t+1)]+=c
            stat=nxt
            total=sum(stat.values());ending=sum(c for (a,t),c in stat.items() if not t)
            if i==178:assert total==30536642251142347
            actual=sum(event(x,i) for x in range(2,1<<i)) if i<=22 else ''
            if actual!='':assert actual>=ending
            row=[i,total,ending,i**1.5*total/l**i,actual];wr.writerow(row)
            if i in [12,18,22,100,178,1000]:print('counts',*row)
def verify_full():
    with open('full.csv') as f:rows=list(csv.reader(f))
    assert len(rows)==51
    assert [sum(int(r[j]) for r in rows[1:-1]) for j in range(3,9)]==list(map(int,rows[-1][3:]))
    for row in rows[1:-1]:
        i,a,t,f,g,w,x,y,c=map(int,row)
        assert f*g==w and x+y==c
    assert int(rows[-1][5])==30536642251142347
    assert int(rows[-1][-1])==1820181220
    print('Full count cross-check passed')
if __name__=='__main__':
    if '--full' in sys.argv:verify_full()
    else:grid();growth()
