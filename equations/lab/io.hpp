#pragma once
#include <bits/stdc++.h>
using namespace std;
namespace study{
using M=uint32_t;
constexpr int L=18, D=16, W=32, MAX=7;
constexpr double Reject=52.0;
struct Sample{
 double x[L],y[L],w[L]; // x, raw observed displacement, estimated gain
 double sd,old;
};
struct Base{int g,p,s,q,b,a,h,c,k,n,d,same;};
struct Prediction{
 M mask=0;int16_t t[MAX]{},s=1;
 int8_t choice=0,source=0;  // 0 original, 1 replacement, 2 abstention
};
template<class T>void put(ostream& o,const T& x){o.write((const char*)&x,sizeof(x));}
template<class T>void get(istream& o,T& x){o.read((char*)&x,sizeof(x));assert(o);}
inline double timer(){return double(clock())/CLOCKS_PER_SEC;}
int cnt(M m){return __builtin_popcount(m);}
int bit(M m){return __builtin_ctz(m);}
constexpr M P=(1u<<16)-1,Q=~P;
string names(M m){
 string r;
 for(;m;m&=m-1){
  int h=bit(m);if(!r.empty())r+=",";
  if(h>=16)r+="y*";if(h&1)r+="sign*";r+="x^"+to_string((h%16)/2+1);
 }
 return r;
}
}
