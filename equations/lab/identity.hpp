#pragma once
#include "../api.hpp"
#include "io.hpp"
namespace grade{
using namespace study;
struct Edge {int a,b;};
int ip(int x,int n){int t=1;while(n--)t*=x;return t;}
int side(Edge x,const Base& v,int s){
 int g=v.d*ip(abs(x.a),v.p)*(s>0?1:v.s)-v.n*ip(x.b,v.p);
 return (g>0)-(g<0);
}
bool eq(const Poly& p,const Poly& q,const Piece& u){
 long long c[17]={};
 for(int i=0;i<9;i++)if(p[i]||q[i])for(int j=0;j<9;j++)
  c[i+j]+=1LL*p[i]*u.q[j]-1LL*q[i]*u.p[j];
 for(auto x:c)if(x)return false;return true;
}
bool original(const Cert& cert,const Base& v){
 int a=-3,b=1;for(int k=0;k<cert.n;k++){
  auto &h=cert.s[k];
  for(int s:{-1,1}){
   if((s<0&&a>=0)||(s>0&&h.a<=0))continue;
   Edge lo=a<0&&s>0?Edge{0,1}:Edge{a,b},hi=h.a>0&&s<0?Edge{0,1}:Edge{h.a,h.b};
   int l=side(lo,v,s),r=side(hi,v,s);if(l*r<0)return false;
   int sign=l?l:r;assert(sign);
   int u=s>0?1:v.s*ip(-1,v.p),w=s>0?1:v.b*ip(-1,v.q);
   Poly p{0,v.a*v.d,v.h*v.d,v.c*v.d};
   p[v.p+v.q]+=v.k*sign*w*u*v.d;p[v.q]-=v.k*sign*w*v.n;
   if(!v.q)p[0]-=v.k*abs(v.n);
   if(!eq(p,{v.d},h))return false;
  } a=h.a;b=h.b;
 }return true;
}
Piece recovered(const Prediction& v,int s){
 Poly p{},q{v.s};int j=0;
 for(M m=v.mask;m;m&=m-1){
  int r=bit(m);
  (r<16?p:q)[1+(r%16)/2]+=v.t[j++]*(r%2?s:1);
 }
 return Piece{3,1,p,q};
}
bool replacement(const Cert& c,const Prediction& v){
 Piece left=recovered(v,-1),right=recovered(v,1);
 for(int i=0;i<c.n;i++){
  if((i==0||c.s[i-1].a<0)&&!eq(left.p,left.q,c.s[i]))return false;
  if(c.s[i].a>0&&!eq(right.p,right.q,c.s[i]))return false;
 }
 return true;
}
}
