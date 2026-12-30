#include "supp_policy.hpp"
#include "worlds.hpp"
using namespace nextlab;
using namespace hidden;
struct Sink{
 ofstream out;
 void u(int v){assert(v>=0&&v<256);out.put(char((unsigned char)v));}
 void i(int v){assert(v>=-128&&v<=127);out.put(char(v));}
 void s(int v){assert(abs(v)<32000);u(v&255);u((v>>8)&255);}
 void hyp(const Hyp& h,const Engine& e){
  auto r=e.frac[h.r];
  u(h.op.key());i(h.a);i(h.b);i(h.c);i(h.k);i(r.n);u(r.d);
 }
 void measure(const Pilot& d,const Equation& w){
  // The correct context extends far beyond 8 bits. Store signed errors.
  u(d.g);for(int z=0;z<15;z++)s(d.a[z]-w.A[z]);
  for(int z=1;z<15;z++)s(d.b[z]-w.B[z]);
 }
};
bool exact(const Hyp& h,const Equation& w,const Engine& e){
 auto r=e.frac[h.r];
 int p=w.f==4?2:1,s=w.f==4?1:-1,q=w.f==4?1:w.f,b=w.f==4?1:(q%2?-1:1);
 return h.op==Op{p,s,q,b} && r.n*w.h==r.d*w.z&&h.a==w.linear&&h.b==w.square&&h.c==w.cubic&&h.k==w.jump;
}
void verify(const Trace& t,const Equation& w,const Engine& e){
 auto& l=t.l;auto& d=t.d;
 for(int j=0;j<l.n;j++){
  auto& h=l.a[j];double v=0;
  for(int i=0;i<N;i++)v+=pow((h.eval(mesh[i])-d.y[i])/d.noise,2);
  for(int i=0;i<T;i++){
   double x=t.loc[i]>50?extra[i]:t.loc[i]/12.;
   v+=pow((d.b[t.where[i]]*h.eval(x)-t.value[i])/d.noise,2);
  }
  assert(abs(v-h.loss)<=1.e-5*(1+v));
  for(int a=0;a<j;a++){
   auto& c=l.a[a];
   assert(c.r!=h.r||c.a!=h.a||c.b!=h.b||c.c!=h.c||c.k!=h.k||!(c.op==h.op));
  }
  if(exact(h,w,e))for(int k=-41;k<=41;k++)assert(abs(h.eval(k/31.)-w.H(k/31.))<1e-9);
 }
}
int main(int argc,char** argv){
 assert(argc>=3);double st=double(clock())/CLOCKS_PER_SEC;
 string name=argv[1],dir=argv[2];bool inputs=name=="truth";
 Variant p(inputs?"full":name);Language m;load(m);
 Sink s{ofstream(dir+"/"+name+".bin",ios::binary)};assert(s.out);
 int wins[5]={};int n=argc==3?1000000:stoi(argv[3]);
 for(int id=0;id<n;id++){
  int i=n==1000000?id:200000*(id%5)+(id/5);
  Equation w(i,0x41e6c3669b3267a3ULL);for(auto& v:w.A)v+=1000000;
  if(inputs){
   s.u(w.g);s.i(w.linear);s.i(w.square);s.i(w.cubic);s.i(w.jump);s.i(w.z);s.u(w.h);continue;
  }
  Trace t;RNG r{U(id)*0xa19a0639bb15baa9ULL+0x0dfe402baa7609d3ULL};
  solve(w,m,p,t,r);
  auto& d=t.d;auto& a=t.l;
  if(id%137==0||n<1000000)verify(t,w,m.engine);
  bool outer=w.g==d.g&&w.A==d.a&&w.B==d.b;
  int rank=0;
  for(int k=0;k<a.n;k++)if(exact(a.a[k],w,m.engine)){assert(!rank);rank=k+1;}
  wins[w.f]+=outer&&rank==1;
  s.measure(d,w);s.hyp(a.a[0],m.engine);s.hyp(t.start,m.engine);
  s.u(a.level);s.u(a.work);s.u(a.n);s.u(rank);s.u(t.swaps);
  s.u(w.units);s.u(w.by[0]);s.u(w.by[1]);s.u(w.by[2]);
  s.s(round(10000*t.mass));s.s(round(10000*t.initialMass));
  s.s(round(min(30000.,a.a[0].loss*100)));
  s.u(t.where[0]);s.i(d.b[t.where[0]]);
  for(int k=0;k<T;k++)s.i(t.loc[k]);
  if((id+1)%100000==0){
   double sec=double(clock())/CLOCKS_PER_SEC-st;
   cerr<<name<<" "<<id+1<<" "<<sec<<endl;assert(sec+225<=500);
  }
 }
 s.out.close();assert(s.out);
 double cpu=double(clock())/CLOCKS_PER_SEC-st;
 cout<<name<<" "<<n<<" "<<setprecision(10)<<cpu<<" "<<cpu+225;
 for(auto v:wins)cout<<" "<<v;
 cout<<" "<<accumulate(wins,wins+5,0)<<endl;assert(cpu+225<=500);
}
