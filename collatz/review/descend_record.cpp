#include "rank.hpp"
// Exact modulo 2^178. The longest word possible before a detected event is checked at runtime.
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t; using W=unsigned __int128;using I=uint32_t;
constexpr int H=178, TARGET=154;
constexpr W Mask=(W(1)<<(H-64))-1,Limit=W(1)<<(TARGET-64);
struct Acc {
 U n=0,s1=0,s2=0,s3=0;
 void visit(U a,U b,U c){n++;s1+=a;s2+=b;s3+=c;}
};
Acc freq[156][1025][2];
void save(){
 for(int i=0;i<156;i++)for(int j=0;j<=1024;j++)for(int k=0;k<2;k++){
  auto h=freq[i][j][k];if(!h.n)continue;
  cout<<-1<<" "<<i<<" "<<j<<" "<<k<<" "<<h.n<<" "<<h.s1<<" "<<h.s2<<" "<<h.s3<<"\n";
 }
}
struct Nat{W hi;U lo;};
bool operator<(Nat a,Nat b){return a.hi<b.hi||(a.hi==b.hi&&a.lo<b.lo);}
Nat operator+(Nat a,Nat b){U lo=a.lo+b.lo;return {(a.hi+b.hi+(lo<a.lo))&Mask,lo};}
Nat readnum(){U a,b,c;cin>>a>>b>>c;assert(cin&&a<(U(1)<<(H-128)));return{(W(a)<<64)+b,c};}
void out(W a){if(a>9)out(a/10);cout<<int(a%10);}
struct Node{int n;int t[4];Nat delta[4];} g[2][8000];
struct __attribute__((packed)) Entry{U a,b;I prev;};
vector<Entry> pool;
vector<I> head;
int digit,shift;I mask;
U cnt,lp,rp,hits,drops,checklo,checkhi;int longest;
Nat least,witness;
codec::Writer wr;
struct Rule{U m,b;} rule[4096];
void rules(){
 for(I k=0;k<4096;k++){
  U x=k,m=1;
  for(int i=0;i<12;i++){if(x&1){x=(3*x+1)/2;m*=3;}else x>>=1;}
  rule[k]={m,x};
 }
}
// y = hi*2^64 + lo. The unmodded trajectory is evaluated from x.
int event(Nat x){
 Nat y=x;
 for(int j=0;j<168;j+=12){
  auto [m,b]=rule[y.lo&4095];
  assert(y.hi<(W(1)<<115) && m<(1u<<20));
  W t=(((y.hi&4095)<<52)+(y.lo>>12))*m+b;
  y={(y.hi>>12)*m+(t>>64),U(t)};
 }
 for(int j=168;j<=1024;j++){
  if(y<x){drops++;return j;}
  if((y.lo&7)==7){hits++;return j;}
  assert(y.hi<(W(1)<<126));
  W u=(W(y.hi&1)<<63)+(y.lo>>1);
  if(y.lo&1){
   W z=3*u+2;
   y={3*(y.hi>>1)+(z>>64),U(z)};
  }else y={y.hi>>1,U(u)};
 }
 cerr<<"unresolved\n";abort();
}
void right(int i,Nat z){
 auto &v=g[1][i];
 if(v.n){for(int j=0;j<v.n;j++)right(v.t[j],z+v.delta[j]);return;}
 assert(!z.lo);
 I a=z.hi>>shift;
 pool.emplace_back(Entry{U(z.hi>>64),U(z.hi),head[a]});head[a]=++rp;
}
void left(int i,Nat z){
 auto &v=g[0][i];
 if(v.n){for(int j=0;j<v.n;j++)left(v.t[j],z+v.delta[j]);return;}
 lp++;I a=((-z.hi)&Mask)>>shift;
 for(I j:{a,(a+1)&mask})for(I l=head[j];l;){
  auto v=pool[l-1];l=v.prev;
  W y=(z.hi+(W(v.a)<<64)+v.b)&Mask;
  if(y>=Limit)continue;
  Nat x{y,z.lo};assert(x.lo&1);
  cnt++;checklo+=x.lo;checkhi+=U(x.hi);
  if(x<least)least=x;
  U was=hits;int t=event(x);U c=U(x.hi>>64);
  int bits=c?192-__builtin_clzll(c):x.hi?128-__builtin_clzll(U(x.hi)):64-__builtin_clzll(x.lo);
  wr.record(x.lo,x.hi,t,hits!=was);
  freq[bits][t][hits!=was].visit(x.lo,U(x.hi),c);
  if(t>longest){witness=x;longest=t;}
 }
}
int main(int argc,char **argv){
 rules();int n,k;cin>>n>>k;assert(n<8000);
 for(auto &g0:g)for(int j=0;j<n;j++){
  auto &v=g0[j];cin>>v.n;assert(v.n<=4);
  for(int t=0;t<v.n;t++){cin>>v.t[t];v.delta[t]=readnum();}
 }
 set<int> selected;
 for(int t=1;t<argc;t++)selected.insert(atoi(argv[t]));
 for(int h=0;h<k;h++){
  int i,j;cin>>i>>j;Nat e=readnum();U a,b;cin>>a>>b;assert(cin&&b&&b<=33554432);
  if(!selected.empty()&&!selected.count(h))continue;
  digit=min(H-TARGET,64-__builtin_clzll(b));shift=H-64-digit;mask=(1u<<digit)-1;
  head.assign(1u<<digit,0);pool.clear();pool.reserve(b);
  lp=rp=hits=drops=cnt=checklo=checkhi=longest=0;least={Limit,0};witness={0,0};
  right(j,{0,0});assert(rp==b);
  left(i,e);assert(lp==a&&cnt==hits+drops);
  cout<<h<<" "<<a<<" "<<b<<" "<<cnt<<" "<<hits<<" "<<drops<<" "<<longest<<" ";
  out(least.hi);cout<<" "<<least.lo<<" ";out(witness.hi);cout<<" "<<witness.lo<<" "<<checklo<<" "<<checkhi<<endl;
 }
 wr.close();save();
}
