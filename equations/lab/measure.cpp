#include "world.hpp"
using namespace testbed;
int main(int argc,char** argv){
 assert(argc==5);int trial=stoi(argv[1]),n=stoi(argv[2]);string dir=argv[3];int start=stoi(argv[4]);
 ofstream o(dir+"/samples",ios::binary),lab(dir+"/labels",ios::binary),s(dir+"/trace.txt");assert(o&&lab&&s);
 double st=timer(),rerr=0;Language l;load(l);Variant v("cube");int count=0;
 for(int i=start;i<start+n;i++){
  World w(trial,i);Trace t;RNG r{0x928f379df2ULL+U(i)};solve(w,l,v,t,r);
  auto& d=t.d;auto& a=t.l.a[0];auto& op=a.op;auto b=l.engine.frac[a.r];
  Base x{d.g,op.p,op.s,op.q,op.b,a.a,a.b,a.c,a.k,b.n,b.d,w.g==d.g&&w.A==d.a&&w.B==d.b};
  put(lab,x);
  Sample y{};y.sd=d.noise;y.old=0;
  for(int j=0;j<18;j++){
   y.x[j]=j<12?mesh[j]:t.loc[j-12]/12.;
   y.y[j]=j<12?d.y[j]:t.value[j-12];y.w[j]=j<12?1.:d.b[t.where[j-12]];
   double dev=(y.y[j]-y.w[j]*a.eval(y.x[j]))/y.sd;y.old+=dev*dev;
  }
  assert(isfinite(y.old));rerr=max(rerr,abs(y.old-a.loss)/(1+y.old));
  count+=y.old<=Reject;
  assert(w.units==144&&w.by[0]==44&&w.by[1]==14&&w.by[2]==18);
  put(o,y);
 }
 o.close();lab.close();assert(o&&lab);
 s<<setprecision(12)<<trial<<" "<<start<<" "<<n<<" "<<timer()-st<<" "<<count<<" "<<rerr<<endl;
}
