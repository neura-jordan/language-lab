#define main supplemental_main
#include "supp.cpp"
#undef main
struct Memory{
 int count[120][65]{},nf[65]{};
 double price[2][65]{};
 Memory(Engine& e){for(auto r:e.frac)nf[r.d]++;}
 void advance(int block){
  if(block<2)return;
  for(int which=0;which<2;which++){
   int i=which?block-2:0;
   for(int d=2;d<=64;d++)price[which][d]=-2*log((1.+count[i][d]+count[i+1][d])/nf[d]);
  }
 }
 array<int,3> choose(const Trace& tr,const Engine& e,int block){
  auto& a=tr.l;
  int d=e.frac[a.a[0].r].d;
  if(tr.mass>=.95&&a.a[0].loss<=40)count[block][d]++;
  array<int,3> ans{};
  for(int i=0;i<2;i++){
   double best=1e100;
   for(int j=0;j<a.n;j++){
    auto& h=a.a[j];
    double cost=h.loss+price[i][e.frac[h.r].d];
    if(cost<best){best=cost;ans[1+i]=j;}
   }
  }
  return ans;
 }
};
int main(){
 double st=double(clock())/CLOCKS_PER_SEC;
 Language m;load(m);Variant policy("cube");
 Memory mem(m.engine);
 Sink s{ofstream("stream/online.bin",ios::binary)};assert(s.out);
 int wins[2][3]={};
 for(int id=0;id<1200000;id++){
  int block=id/10000;
  if(!(id%10000))mem.advance(block);
  bool shift=id>=1000000;
  int j=id%1000000;
  int i=200000*(j%5)+j/5;
  Equation w(i,shift?0x26dc1c6235924443ULL:0x23747fc4bc2e08e4ULL);
  for(auto& v:w.A)v+=shift?4000000:3000000;
  RNG r{U(id)*0x239fca84ced55b57ULL+0xe90ec9f1da41f482ULL};
  if(shift){
   w.h=12+2*r.pick(27);
   do{w.z=r.nz(4*w.h/5);}while(w.z%2==0);
   if(w.f==4)w.z=abs(w.z);
   int common=gcd(w.z,w.h);w.z/=common;w.h/=common;
   w.t=double(w.z)/w.h;
  }
  Trace t;solve(w,m,policy,t,r);
  auto pick=mem.choose(t,m.engine,block);
  if(!(id%137))verify(t,w,m.engine);
  auto& d=t.d;auto& l=t.l;
  bool outer=w.g==d.g&&w.A==d.a&&w.B==d.b;
  s.measure(d,w);
  s.u(w.g);s.i(w.linear);s.i(w.square);s.i(w.cubic);s.i(w.jump);s.i(w.z);s.u(w.h);
  for(int q=0;q<3;q++){
   auto& a=l.a[pick[q]];
   s.hyp(a,m.engine);s.u(pick[q]);
   wins[shift][q]+=outer&&exact(a,w,m.engine);
  }
  s.s(round(10000*t.mass));s.s(round(min(30000.,100*l.a[0].loss)));
  s.u(t.mass>=.95&&l.a[0].loss<=40);
  s.u(w.units);s.u(w.by[0]);s.u(w.by[1]);s.u(w.by[2]);
  for(int k=0;k<T;k++)s.i(t.loc[k]);
  s.u(t.where[0]);s.i(d.b[t.where[0]]);
  if((id+1)%100000==0){
   double sec=double(clock())/CLOCKS_PER_SEC-st;
   cerr<<id+1<<" "<<sec<<endl;assert(sec+225<=500);
  }
 }
 s.out.close();assert(s.out);
 ofstream hist("stream/distribution.csv");
 hist<<"block,denominator,high_confidence_count\n";
 for(int i=0;i<120;i++)for(int d=2;d<=64;d++)hist<<i<<","<<d<<","<<mem.count[i][d]<<"\n";
 hist.close();assert(hist);
 double cpu=double(clock())/CLOCKS_PER_SEC-st;assert(cpu+225<500);
 cout<<"online 1200000 "<<setprecision(10)<<cpu<<" "<<cpu+225;
 for(auto& row:wins)for(int x:row)cout<<" "<<x;cout<<endl;
}
