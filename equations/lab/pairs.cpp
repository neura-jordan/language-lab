// Post-hoc test only. Generate counterfactual contexts holding every
// draw fixed except the stop mechanism on design B.
#include "world.hpp"
using namespace testbed;
int main(){
 int t=2;long a[4]={},b[4]={};long compared=0;
 for(int i=4;i<1000000;i+=6){
   auto law1=law(t,i);assert(law1.n==3);
   // Its center is exactly the fixed reference variant.
   const auto u=law1.s[1];Cert v;v.add(u.p,u.q);
   hidden::Equation w(i,seeds[t]);int kind=G[w.g].k;
   int radius=kind==2?1:kind==3?3:2;
   a[kind-2]++;
   if(u.a>=radius*u.b){
     b[kind-2]++;
     // The extrema of the multilinear signal lie at the corners.
     for(int m=0;m<16;m++){
       Z z{};for(int j=0;j<4;j++)z[j]=m&(1<<j)?1:-1;
       double x=G[w.g](z);assert(abs(x)<=radius);
       assert(abs(v.at(x)-law1.at(x))<1e-12);
     }
     compared++;
   }
 }
 for(int j=0;j<4;j++)cout<<"kind "<<j+2<<" total "<<a[j]<<" hidden "<<b[j]<<endl;
 cout<<"indistinguishable across all settings in exact arithmetic "<<compared<<endl;
}
