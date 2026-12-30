// Post-unblinding diagnostics. No call from a solver. Checks a structural
// obstruction on every scalar response and independently regrades outputs.
#include "world.hpp"
using namespace testbed;
using PolySig=vector<int>;
PolySig key(Cert v){
 PolySig r;
 for(int i=0;i<v.n;i++){
  r.push_back(v.s[i].a);r.push_back(v.s[i].b);
  for(int x:v.s[i].p)r.push_back(x);
  for(int y:v.s[i].q)r.push_back(y);
 }
 return r;
}
int deg(Poly p){for(int i=8;i>=0;i--)if(p[i])return i;return -1;}
bool different(Piece a,Piece b){
 // Exact evaluations at 17 points suffice for a cross product of degree 16.
 for(long long j=-8;j<=8;j++){
   auto calc=[&](Poly v){long long w=0;for(int i=8;i>=0;i--)w=w*j+v[i];return (__int128)w;};
   if(calc(a.p)*calc(b.q)!=calc(a.q)*calc(b.p))return true;
 }
 return false;
}
bool check(const Cert& c,int i){
 // A nonconstant piece of degree(P)<=degree(Q) cannot be polynomial.
 auto a=c.s[c.n-1];assert(deg(a.p)<=deg(a.q)&&deg(a.p)>=0);
 bool nonconstant=false;
 for(int j=0;j<=8;j++)for(int k=0;k<j;k++)if(1LL*a.q[j]*a.p[k]!=1LL*a.q[k]*a.p[j])nonconstant=true;
 assert(nonconstant);
 if(i>=3){
  assert(c.n>1&&c.s[c.n-2].a>0&&different(c.s[c.n-2],a));return false;
 }
 // The reduced denominator on the positive half has coprime integer
 // coefficients and the numerator is a nonzero multiple of x.
 int d=0;for(int z:a.q)d=gcd(d,abs(z));
 assert(d>=1&&a.p[1]%d==0&&a.q[0]>0&&a.p[1]&&deg(a.p)==1&&!a.p[0]);
 assert(abs(a.p[1])<=255&&a.q[1]<=255&&a.q[2]<=255);
 return a.q[0]/d<=12;
}
bool other(const Cert& c,const Prediction& p){
 for(int side:{-1,1}){
  Piece z;z.q[0]=p.s;
  int t=0;
  for(int j=0;j<32;j++)if((p.mask>>j)&1){
   int a=1+(j%16)/2;
   (j>=16?z.q:z.p)[a]+=p.t[t++]*(j%2?side:1);
  }
  for(int k=0;k<c.n;k++)if((side==1?c.s[k].a>0:(k==0||c.s[k-1].a<0))&&different(z,c.s[k]))return false;
 }
 return true;
}
int main(int argc,char**argv){
 assert(argc==3);
 string dir=argv[1];int trial=stoi(argv[2]);int n=trial==1?6000:1000000;
 const int count[]={56,30,30,168,180,1008};
 map<PolySig,int> types[6];int possible[6]{};
 for(int f=0;f<6;f++){
  for(uint64_t i=0;i<16384&&int(types[f].size())<count[f];i++){
   auto c=f%3==0?A::make(f/3,i):f%3==1?B::make(f/3,i):C::make(f/3,i);
   auto s=key(c);
   if(!types[f].count(s)){
    possible[f]+=check(c,f);int k=types[f].size();types[f][s]=k;
   }
  }
  assert(int(types[f].size())==count[f]);
  cout<<"family "<<f<<" total "<<count[f]<<" expressible "<<possible[f]<<endl;
 }
 ifstream b(dir+"/labels",ios::binary),y(dir+"/outcomes",ios::binary);
 string names[]={"blank","solo","permuted","aligned"};ifstream a[4];
 for(int j=0;j<4;j++)a[j].open(dir+"/"+names[j]+".bin",ios::binary);
 ofstream out(dir+"/bounds",ios::binary);
 long counts[6]{},ok=0;
 for(int i=0;i<n;i++){
  int f=family(trial,i);auto c=law(trial,i);auto h=key(c);
  assert(types[f].count(h));int idx=types[f].at(h);
  bool can=check(c,f);counts[f]+=can;
  Base v;get(b,v);unsigned char z[10];get(y,z);
  assert(f==z[0]&&z[1]==v.same&&!(z[2]&1));
  for(int j=0;j<4;j++){
   Prediction t;get(a[j],t);
   bool solved=t.choice==1&&v.same&&other(c,t);
   assert(!solved||can);assert(solved==((z[2]>>(j+1))&1));ok+=solved;
  }
  uint16_t code=idx|(can<<11);put(out,code);
 }
 cout<<"representable";for(long c:counts)cout<<' '<<c;cout<<endl;
 cout<<"checked "<<4LL*n<<" predictions, exact "<<ok<<endl;
}
