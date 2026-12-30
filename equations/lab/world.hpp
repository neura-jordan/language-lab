#pragma once
#include "../api.hpp"
#include "../base/supp_policy.hpp"
#include "../base/worlds.hpp"
#include "io.hpp"
#ifndef TOY
#include "../A/challenge.hpp"
#include "../B/challenge.hpp"
#include "../C/challenge.hpp"
#endif
namespace testbed {
using namespace nextlab;
using namespace study;
const uint64_t seeds[]={0x1d398432ab15473ULL,0x7cae0b14396ff14ULL,0x7026ec914c31a71ULL,0xbc469982fc8ba75ULL};
int family(int trial,int i){return trial==3?6:trial==0?i%3:i%6;}
Cert law(int trial,int i){
 int f=family(trial,i);if(f==6)return {};
 uint64_t u=seeds[trial]+0x93db883e26c517adULL*i;RNG r{u};uint64_t seed=r();
 #ifndef TOY
 if(f%3==0)return A::make(f/3,seed);
 if(f%3==1)return B::make(f/3,seed);
 return C::make(f/3,seed);
 #else
 Cert v;int a=1+int(seed%7),b=2+(seed/7)%4;
 if(f%3==0)v.add({0,a,0,0,0,b,0,f/3});
 if(f%3==1)v.add({0,a,f/3},{2,0,b});
 if(f%3==2){v.add({0,a,-b,0,f/3},{1},0);v.add({0,a,b,0,f/3});}
 return v;
 #endif
}
struct World:hidden::Equation{
 Cert l;
 World(int trial,int i):hidden::Equation(trial==3?(i%5)*200000+i/5:i,seeds[trial]),l(law(trial,i)){
    // Independent intercepts separate draws and are invisible to link search.
    int val=20000000+trial*1000000+int((i*783169LL+23137)%1000000);
    int delta=val-A[0];for(auto &v:A)v+=delta;
    if(trial!=3){assert(l.n>0&&l.s[l.n-1].a==3&&l.s[l.n-1].b==1&&abs(l.at(0))<1e-9);}
 }
 double observe(int wi,const Z& u,int tier)override{
   double x=G[g](u),v=l.n?l.at(x):H(x);assert(isfinite(v));
   return A[wi]+B[wi]*v+sigma*noise.noise()/(1<<(2*tier));
 }
};
}
