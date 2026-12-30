from pathlib import Path
d=Path('fast');d.mkdir(exist_ok=True)
for k in ['io.hpp','search.cpp']:
 (d/k).write_bytes((Path('lab')/k).read_bytes())
s=Path('lab/synthesis.hpp').read_text()
def swap(a,b):
 global s
 assert s.count(a)==1
 s=s.replace(a,b)
swap("if(w){nz|=M(1)<<sy.ix[i];if(scale>1)scale=gcd(abs(w),scale);}","if(w)nz|=M(1)<<sy.ix[i];")
swap("""   if(scale>1||!(nz&P))continue;
   double err=0,pen=1.5*cnt(nz)+.3*log(b);
   for(int i=0;i<n;i++)pen+=.05*log(1+abs(c[i]));
   double lim=min(Reject+.00001,f.val-pen)*alpha;""","""   if(!(nz&P))continue;
   // Penalties are nonnegative. Test a looser bound before computing them.
   double err=0;
   double lim=min(Reject+.00001,f.val)*alpha;""")
swap("""   if(err<=Reject&&err+pen<f.val){""","""   if(err>Reject||err>=f.val)continue;
   for(int i=0;i<n&&scale>1;i++)scale=gcd(abs(c[i]),scale);
   if(scale>1)continue;
   double pen=1.5*cnt(nz)+.3*log(b);
   for(int i=0;i<n;i++)pen+=.05*log(1+abs(c[i]));
   if(err<=Reject&&err+pen<f.val){""")
swap(""" for(int k=0;k<48;k++)t.fit(k<(int)dict.size()?dict[k]:a.A[k%5],f,7+k);""",""" // Empty slots in the reference repeat a mask already scored by common().
 for(int k=0;k<int(dict.size());k++)t.fit(dict[k],f,7+k);""")
(d/'synthesis.hpp').write_text(s)
