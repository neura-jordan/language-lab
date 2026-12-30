#pragma once
#include <array>
#include <cmath>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <algorithm>
using Poly=std::array<int,9>; // low coefficient first, powers of x
struct Piece{
 int a=3,b=1; // right endpoint a/b, interval starts at previous endpoint, first at -3
 Poly p{},q{1}; // P(x) / Q(x)
 double at(double x) const { double v=0,w=0;for(int i=8;i>=0;--i){v=v*x+p[i];w=w*x+q[i];}return v/w; }
};
struct Cert{
 int n=0;Piece s[6]{};
 void add(Poly p,Poly q={1},int a=3,int b=1){
   assert(n<6 && b>0 && b<=64 && std::gcd(a,b)==1 && a<=3*b && a>-3*b);
   if(n)assert(a*s[n-1].b>s[n-1].a*b);
   s[n++]={a,b,p,q};
 }
 double at(double x)const{
   for(int i=0;i<n;i++) if(x*s[i].b<=s[i].a)return s[i].at(x);
   assert(false);return NAN;
 }
};
// example of mechanics only (identity) Cert c; c.add({0,1}); return c;
