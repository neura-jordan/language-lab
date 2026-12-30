#pragma once
#include "shared.hpp"
namespace hidden {
using namespace std;
struct Equation:Meter{
 RNG noise;
 W A,B;
 int g,f,z,h,linear,square,cubic,jump;
 double t;
 Equation(int id, U seed=0x49fb3d704b1c8a26ULL){
  RNG root{seed+U(id)*0x451b170364f15255ULL};
  RNG r{root()};noise.v=root();
  f=id/200000;assert(0<=f&&f<5);sigma=id%2?.14:.08;
  int kind=2+r.pick(4);
  do{g=r.pick(65);}while(G[g].k!=kind);
  W a{},b{};
  a[0]=13000000+int((639743LL*id+775469)%1000000);b[0]=1;
  for(int i=1;i<15;i++){a[i]=r.pick(3)?0:r.nz(9);b[i]=r.pick(3)?0:r.nz(6);}
  A=settings(a);B=settings(b);
  linear=r.nz(3);square=r.nz(3);cubic=f==0?0:r.nz(3);jump=r.nz(3);
  do{h=11+2*r.pick(27);}while(h==37);
  z=r.nz(4*h/5);if(f==4)z=abs(z);
  int v=gcd(z,h);z/=v;h/=v;t=double(z)/h;
 }
 double H(double x)const{
  double a=linear*x+square*x*x+cubic*x*x*x;
  // Two branches meet where the signed difference changes direction.
  double gap;
  switch(f){
   case 0:gap=x>=t?x-t:t-x;gap-=abs(t);break;
   case 1:gap=(x>=t?1:-1)*(x*x-t*x);break;
   case 2:gap=(x>=t?1:-1)*x*x*(x-t);break;
   case 3:gap=(x>=t?1:-1)*x*x*x*(x-t);break;
   default:gap=(x*x>=t?1:-1)*(x*x-t)*(x>=0?x:-x);
  }
  return a+jump*gap;
 }
 double observe(int wi,const Z& u,int tier)override{
  return A[wi]+B[wi]*H(G[g](u))+sigma*noise.noise()/(1<<(2*tier));
 }
};
}
