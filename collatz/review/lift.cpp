// Evaluate an upper bound over both possible lifts of the low bits of T^i(x).
// Inputs are exact nonnegative integer upper bounds produced by lift.py.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using V=unsigned __int128;
using V64=uint64_t;
void writev(V v){if(v>=10)writev(v/10);cout<<int(v%10);}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int P,M,h,l,D;
 cin>>P>>M>>h>>l>>D;assert(P>=2&&(P&(P-1))==0&&(M==1||M==3));
 using Row=vector<V>;
 int stride=P*M;
 vector<Row> rows(l+1);
 rows[0].resize(stride*D);
 for(int i=1;i<=l;i++){
  V64 tail;cin>>tail;
  vector<V64> first(D);
  for(auto& v:first)cin>>v;
  auto& R=rows[i];R.resize(stride*D);
  for(int j=0;j<P;j++)for(int r=0;r<M;r++)for(int g=0;g<D;g++){
   R[(M*j+r)*D+g]=V(tail)+(r||M==1?first[g]:0);
  }
 }
 for(int i=h-1;i>=0;i--){
  int n,d,add;cin>>n>>d>>add;assert(cin&&n>0&&d<=D);
  vector<int> idx(d);
  for(int& v:idx){cin>>v;assert(0<=v&&v<D);}
  vector<Row> tmp(n+1);
  tmp[0].resize(d*stride);
  for(int a=1;a<=n;a++){
   int child[2],delta;cin>>child[0]>>child[1]>>delta;assert(cin);
   for(int k:child)assert(k>=0&&k<int(rows.size()));
   auto& f=tmp[a];f.resize(d*stride);
   auto jump=[&](int z){return ((z%2?3*z+1:z)/2)%P;};
   for(int j=0;j<P;j++){
    int low=jump(j),high=jump(j+delta);
    int low1=jump(j+P),high1=jump(j+P+delta);
    auto& e=rows[child[j%2]];auto& o=rows[child[1-j%2]];
    for(int r=0;r<M;r++){
     int r1=(r+add)%M;
     const V *x=e.data()+(M*low+r)*D,*xx=e.data()+(M*low1+r)*D;
     const V *y=o.data()+(M*high+r1)*D,*yy=o.data()+(M*high1+r1)*D;
     V* w=f.data()+(M*j+r)*d;
     for(int g=0;g<d;g++)w[g]=max(x[g]+y[idx[g]],xx[g]+yy[idx[g]]);
    }
   }
  }
  tmp.swap(rows);D=d;
 }
 assert(rows.size()==2&&D==1);
 int r;cin>>r;assert(cin&&0<=r&&r<M);
 writev(rows[1][r]);cout<<endl;
}
