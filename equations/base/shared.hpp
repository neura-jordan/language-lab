#pragma once
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct RNG{
 U v;
 U operator()(){
  U a=(v+=0x9e3779b97f4a7c15ULL);
  a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;
  a=(a^(a>>27))*0x94d049bb133111ebULL;
  return a^(a>>31);
 }
 int pick(int n){return (*this)()%n;}
 int nz(int n){int a=pick(2*n);return a<n?a-n:a+1-n;}
 double real(){return (((*this)()>>12)+0.5)*0x1p-52;}
 double noise(){
  double a,b,d;do{a=2*real()-1;b=2*real()-1;d=a*a+b*b;}while(d>=1||d==0);
  return a*sqrt(-2*log(d)/d);
 }
};
// The 65 inner coordinates, ordered by increasing algebraic complexity.
using Z=array<double,4>;
struct Coord{
 int k,i,j,l,m,u,v;
 double operator()(const Z& z)const{
  auto a=z[i],b=z[j],c=z[l];
  switch(k){
   case 0:return a;
   case 1:return a+u*b;
   case 2:return a*b;
   case 3:return a+u*b+v*c;
   case 4:return a*b+u*c;
   default:return a*b-c*z[m];
  }
 }
 Z at(double x)const{Z a={};a[i]=x;if(k==2||k==4||k==5)a[j]=1;return a;}
};
vector<Coord> coordinates(){
 vector<Coord> g;
 for(int i=0;i<4;i++)g.push_back({0,i,0,0,0,0,0});
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
  for(int u:{1,-1})g.push_back({1,i,j,0,0,u,0});
  g.push_back({2,i,j,0,0,0,0});
  for(int k=0;k<4;k++)if(k!=i&&k!=j)for(int u:{1,-1}){
   g.push_back({4,i,j,k,0,u,0});
   if(j<k)for(int r:{-1,1})g.push_back({3,i,j,k,0,u,r});
  }
  for(int k=i+1;k<4;k++)for(int l=k+1;l<4;l++)if(k!=j&&l!=j)g.push_back({5,i,j,k,l,0,0});
 }
 stable_sort(g.begin(),g.end(),[](auto a,auto b){return a.k<b.k;});
 assert(g.size()==65);
 return g;
}
const auto G=coordinates();
// The context channel has 15 unisolvent settings. The first is the origin.
// Settings 1..8 are +/-e_i and 9..14 are e_i+e_j. Coefficients are stored
// as constant, four (linear,square) pairs and six cross terms.
using W=array<int,15>;
W settings(const W& a){
 W r{};r[0]=a[0];int k=9;
 for(int i=1;i<9;i+=2){
  r[i]=a[0]+a[i]+a[i+1];r[i+1]=a[0]-a[i]+a[i+1];
  for(int j=i+2;j<9;j+=2){r[k]=a[0]+a[i]+a[i+1]+a[j]+a[j+1]+a[k];k++;}
 }
 return r;
}
// One reading of the eight-variable equation at a context design setting.
// This function alone makes measured values available to the solver.
struct Meter{
 int units=0,by[3]={};double sigma;
 virtual double observe(int wi,const Z& z,int level)=0;
 double operator()(int wi,const Z&z,int level){
  assert(level>=0&&level<=2&&wi>=0&&wi<15);
  assert((units+(1<<level))<=144);
  for(double a:z)assert(fabs(a)<=1);
  units+=1<<level;by[level]++;return observe(wi,z,level);
 }
 virtual ~Meter()=default;
};
struct Link{
 // Signed, ordinary and mixed monomials compressed by exponent. Folds
 // store |x| times x^(i-1). Coefficients satisfy k*y^2 + Q*y = P.
 int p[6]{},f[6]{},q[6]{1},g[6]{},k=0;
 double eval(double x)const{
  double p0=0,q0=0,s=x>=0?1:-1;
  for(int i=5;i>=1;i--){
   p0=(p0+p[i]+s*f[i])*x;
   q0=(q0+q[i]+s*g[i])*x;
  }
  q0+=1;
  if(!k)return fabs(q0)<1e-9?1e6:p0/q0;
  double d=q0*q0+4*k*p0;
  if(d<0)return 1e6;
  if(q0<0)return (sqrt(d)-q0)/(2*k);
  return 2*p0/(sqrt(d)+q0+1e-100);
 }
};
