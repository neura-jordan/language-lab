from pathlib import Path
import math,sys,csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sympy as sp
sys.path.insert(0,'../independent')
from asymptotics import calc
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.8,'text.color':'#122d38','xtick.color':'#3f5862','ytick.color':'#122d38','pdf.fonttype':42})
fig,ax=plt.subplots(figsize=(6.42,2.03))
x=sp.Symbol('x')
with open('brackets.csv','w') as f:
 w=csv.writer(f);w.writerow(['n','root','lower','upper'])
 for n,c in calc(20):
    if n%3!=2 or n<5:continue
    s=sp.Poly.from_list(c,x)
    ir=s.intervals(eps=sp.Rational(1,10**18))
    assert len(ir)==(n-2)//3 and all(h==1 and 0<a<=b<1 for (a,b),h in ir)
    points=[0.0]
    for j,((a,b),h) in enumerate(ir):
        w.writerow([n,j+1,a,b]);points.append(-math.log10(float(1-(a+b)/2)))
    points+=[5.55]
    for j,(a,b) in enumerate(zip(points,points[1:])):
        ax.barh(n,b-a,left=a,height=1.95,color=('#00675f' if c[-1]*(-1)**j>0 else '#b5572e'),edgecolor='none')
    ax.scatter(points[1:-1],[n]*(len(points)-2),color='white',s=10,marker='|',linewidths=1.2,zorder=4)
ax.set_yticks([5,8,11,14,17,20]);ax.set_ylim(22,3)
ax.set_xlim(0,5.55)
ax.set_xticks(range(6),['0','0.9','0.99','0.999','0.9999','0.99999'])
ax.set_ylabel('Seats',fontsize=9,labelpad=4)
ax.tick_params(length=0)
ax.set_xlabel('Weight x, with the region close to 1 enlarged',fontsize=9,labelpad=5)
ax.spines[:].set_visible(False)
fig.subplots_adjust(left=.085,right=.986,bottom=.245,top=.99)
fig.savefig('flips.pdf',metadata={'CreationDate':None})
