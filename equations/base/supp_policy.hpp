#pragma once
#include "rules.hpp"
namespace nextlab{
struct Variant{
 bool joint=false;int depth=3;bool useGain=true,all=false;string choose="design";
 Variant(string key){
  if(key=="cube")joint=true;
  else if(key=="favor"){joint=true;choose="sensitivity";}
  else if(key=="ends"){joint=true;choose="ends";}
  else if(key=="locked")depth=0;
  else if(key=="once")depth=1;
  else if(key=="fixed"){choose="fixed";useGain=false;}
  else if(key=="gain")choose="fixed";
  else if(key=="location")useGain=false;
  else if(key=="single")choose="sensitivity";
  else if(key=="uniform")choose="random";
  else if(key=="all")all=true;
  else if(key!="full")throw runtime_error("unknown method");
 }
};
struct Trace{
 Pilot d;
 List l;
 int loc[T]{},where[T]{},swaps=0;
 double value[T]{},mass=0,initialMass=0,minPost=1;
 Hyp start;
};
void load(Language& m){
 ifstream f("learned.txt");assert(f);int j;vector<int> w;while(f>>j)w.push_back(j);m.init(w);
}
double prob(const List& l){
 double s=0;for(int i=0;i<l.n;i++)s+=exp(-.5*(l.a[i].loss-l.a[0].loss));
 return 1/s;
}
// Positions include the chart endpoints. Repeated observations are permitted.
// For an affine context response, the joint posterior variance is maximized
// at the setting with the largest estimated absolute multiplier.
constexpr int Zmax=24;
struct Domain{
 Z neg{},pos{};int cap=12;
 Domain(int g,bool extend){
  if(!extend)return;
  int bot=0,top=0;
  for(int j=0;j<16;j++){
   Z z{};for(int i=0;i<4;i++)z[i]=((j>>i)&1)?1.:-1.;
   int v=round(12*G[g](z));
   if(v>top){top=v;pos=z;}
   if(v<bot){bot=v;neg=z;}
  }
  assert(top==-bot&&top>=12&&top<=36);cap=top;
 }
 Z input(int g,int a){
  Z z=abs(a)<=12?G[g].at(a/12.):(a>0?pos:neg);
  assert(abs(G[g](z)-a/12.)<1.e-10);return z;
 }
};
int design(const List& l,int h,bool single,int cap){
 auto &best=l.a[0];double w[K];int k=0;double total=0;
 for(int j=0;j<l.n;j++){
  double s=l.a[j].loss-best.loss;if(s>45)break;
  w[k]=exp(-.5*s);total+=w[k++];
 }
 double top=-1;int arg=0;
 // Vary exact ties without using problem identifiers.
 for(int j=0;j<=Zmax+(cap>12?2:0);j++){
  int a=j>Zmax?((j+h)%2?cap:-cap):((j*7+11*h)%(Zmax+1))-Zmax/2;if(a==0)continue;
  double x=a/(Zmax*.5),z=best.eval(x),u=0,v=0;
  if(single||k==1)v=best.sensitive(x);
  else{
   for(int i=1;i<k;i++){
    double y=l.a[i].eval(x)-z;u+=w[i]*y;v+=w[i]*y*y;
   }
   v=max(0.,v-u*u/total);
  }
  if(v>top+1e-17){arg=a;top=v;}
 }
 return arg;
}
void solve(Meter& meter,Language& m,const Variant& p,Trace& out,RNG& independent){
 auto &d=out.d;auto& l=out.l;
 d.measure(meter);Domain space(d.g,p.joint);
 l=m.infer(d,p.depth,p.all);out.initialMass=prob(l);out.start=l.a[0];
 for(int i=0;i<T;i++){
  int h=p.useGain?d.w:0;
  double x;int a;
  if(p.choose=="fixed"){a=100+i;x=extra[i];}
  else{
   if(p.choose=="random")a=independent.nz(Zmax/2);
   else if(p.choose=="ends")a=i%2?space.cap:-space.cap;
   else a=design(l,i,p.choose=="sensitivity",space.cap);
   x=a/(Zmax*.5);
  }
  double y=meter(h,space.input(d.g,a),2)-d.a[h];
  out.where[i]=h;out.loc[i]=a;out.value[i]=y;
  for(int j=0;j<l.n;j++){
   double err=(y-d.b[h]*l.a[j].eval(x))/d.noise;
   l.a[j].loss+=err*err;
  }
  if(p.choose=="design"||i==T-1){
   auto I=l.a[0];
   l.rank();auto& J=l.a[0];
   out.swaps+=int(I.r!=J.r||I.a!=J.a||I.b!=J.b||I.c!=J.c||I.k!=J.k||I.op.key()!=J.op.key());
  }
 }
 out.mass=prob(l);
 assert(meter.units==144&&meter.by[0]==44&&meter.by[1]==14&&meter.by[2]==18);
}
}
