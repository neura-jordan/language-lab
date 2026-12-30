#pragma once
#include "io.hpp"
namespace study {
// Features recursively multiply x, |x| and the observed output. Equivalent
// products are canonicalized via |x|^2=x^2. Output degree at most one.
struct Fit{
 Prediction rec{};
 double err=1e90, val=1e90;
};
struct Task{
 const Sample& a;
 double feat[L][D],H[33][33],alpha;
 Task(const Sample& r):a(r){
  // Collapse the products in the normal matrix to 3 x 17 x 2 moments.
  double sums[3][17][2]{};
  for(int j=0;j<L;++j){
   double x=r.x[j],y=r.y[j],w=r.w[j],sg=x<0?-1.:1.;
   double z=1./(max(1.,.35*abs(w))*max(1.,x*x));
   double a=z*z*w*w,b=-z*z*w*y,c=z*z*y*y,t=1.;
   for(int k=0;k<=16;++k){
    if(k>0&&k<=8){feat[j][2*k-2]=t;feat[j][2*k-1]=sg*t;}
    sums[0][k][0]+=t*a;sums[1][k][0]+=t*b;sums[2][k][0]+=t*c;
    sums[0][k][1]+=t*sg*a;sums[1][k][1]+=t*sg*b;sums[2][k][1]+=t*sg*c;
    t*=x;
   }
  }
  alpha=r.sd*r.sd;
  for(int i=0;i<32;i++){
   for(int j=0;j<32;j++)H[i][j]=sums[(i>>4)+(j>>4)][2+(i%16)/2+(j%16)/2][(i^j)&1];
   H[i][i]+=alpha*.001;
   H[32][i]=H[i][32]=-sums[1+(i>>4)][1+(i%16)/2][i&1];
  }
  H[32][32]=sums[2][0][0];
 }
 struct System{
  int n,ix[MAX];double U[MAX][MAX],z[MAX],d[MAX],e;
  System(const Task& a,M m){
   n=0;while(m){ix[n++]=bit(m);m&=m-1;}assert(n>0&&n<=MAX);e=a.H[32][32];
   for(int i=0;i<n;i++){
    for(int j=i;j<n;j++){
     double v=a.H[ix[i]][ix[j]];
     for(int k=0;k<i;k++)v-=U[k][i]*U[k][j];
     if(i==j)d[i]=1/(U[i][i]=sqrt(max(v,1.e-15)));
     else U[i][j]=v*d[i];
    }
    double v=a.H[32][ix[i]];
    for(int k=0;k<i;k++)v-=U[k][i]*z[k];
    z[i]=v*d[i];e-=z[i]*z[i];
   }
   e=max(0.,e);
  }
  // Conditional least-squares decrease from appending one generated product.
  double gain(const Task& a,int j)const{
   double v=a.H[32][j],q=a.H[j][j],u[MAX];
   for(int i=0;i<n;i++){
    double b=a.H[ix[i]][j];for(int k=0;k<i;k++)b-=U[k][i]*u[k];
    u[i]=b*d[i];v-=z[i]*u[i];q-=u[i]*u[i];
   }
   return v*v/max(q,1.e-14);
  }
 };
 M extend(M m,M options)const{
  if(cnt(m)>=MAX||!(options&~m))return m;
  System sys(*this,m);M pick=0;double g=-1;
  for(M b=options&~m;b;b&=b-1){
   double v=sys.gain(*this,bit(b));if(v>g){pick=b&-b;g=v;}
  }
  return m|pick;
 }
 struct Pair{
  M A[5]{},B[5]{};
 };
 Pair sketches()const{
  Pair out;
  double h=-1,l=1.e90;
  for(int i=0;i<D;i++){
   M m=M(1)<<i;double g=H[32][i]*H[32][i]/H[i][i];
   if(g>h){out.A[0]=m;h=g;}
   // Begin the second path with one term on each side.
   double ia=1./H[i][i],r=H[32][i]*ia;
   for(int j=D;j<32;j++){
    double v=H[32][j]-r*H[i][j],q=H[j][j]-ia*H[i][j]*H[i][j];
    double e=H[32][32]-g-v*v/max(q,1.e-13);
    if(e<l){l=e;out.B[0]=m|(M(1)<<j);}
   }
  }
  for(int i=1;i<5;i++){
    out.A[i]=extend(out.A[i-1],P);out.B[i]=extend(out.B[i-1],P|Q);
  }
  return out;
 }
 void fit(M mask,Fit& f,int src)const{
  if(!(mask&P)||cnt(mask)>MAX)return;
  System sy(*this,mask);
  int c[MAX]={};int n=sy.n;
  for(int b=1;b<=12;b++){
   int scale=b;M nz=0;
   for(int i=n-1;i>=0;i--){
    double g=b*sy.z[i];for(int j=i+1;j<n;j++)g-=sy.U[i][j]*c[j];
    int w=c[i]=int(nearbyint(clamp(g*sy.d[i],-255.,255.)));
    if(w){nz|=M(1)<<sy.ix[i];if(scale>1)scale=gcd(abs(w),scale);}
   }
   if(scale>1||!(nz&P))continue;
   double err=0,pen=1.5*cnt(nz)+.3*log(b);
   for(int i=0;i<n;i++)pen+=.05*log(1+abs(c[i]));
   double lim=min(Reject+.00001,f.val-pen)*alpha;
   if(lim<=0)continue;
   for(int j=0;j<L;j++){
    double v=0,w=b;
    for(int k=0;k<n;k++){
     int t=sy.ix[k];double p=feat[j][t%16]*c[k];if(t<16)v+=p;else w+=p;
    }
    if(abs(w)<1.e-9){err=1e99;break;}
    double delta=a.w[j]*v/w-a.y[j];err+=delta*delta;
    if(err>lim)break;
   }
   err/=alpha;
   if(err<=Reject&&err+pen<f.val){
    f.err=err;f.val=err+pen;f.rec={};f.rec.mask=nz;f.rec.s=b;f.rec.source=src;
    int k=0;for(int j=0;j<n;j++)if(c[j])f.rec.t[k++]=c[j];
   }
  }
 }
};
using Msg=Task::Pair;
using Dict=vector<M>;
Fit common(const Task& t,const Msg& a){
 Fit f;
 for(int k=0;k<5;k++){t.fit(a.A[k],f,1);t.fit(a.B[k],f,2);}
 return f;
}
void addmsg(const Task& t,const Msg& a,const Msg& b,Fit& f){
 // Each path can receive four partial terms from each of the other's
 // first five guesses. All fitting is redone against the recipient's data.
 for(int j=0;j<5;j++)for(int k=0;k<4;k++){
  M x=a.A[j]|(b.B[k]&Q);
  M y=a.B[k]|(b.A[j]&P);
  if(cnt(x)>MAX)x=a.A[j]|((b.B[k]&Q)&-(b.B[k]&Q));
  if(cnt(y)>MAX)y=(a.B[k]&Q)|b.A[j];
  if(cnt(y)>MAX)y=a.B[k]|(b.A[0]&P);
  t.fit(x,f,3);t.fit(y,f,4);
 }
}
void independent(const Task& t,const Msg& a,Fit& f){
 // Forty independent moves. The first path adds one feedback term.
 // The second drops or adds one of the lowest order numerator terms.
 for(int j=0;j<5;j++)for(int k=0;k<4;k++){
   t.fit(a.A[j]|(M(1)<<(16+k)),f,5);
   M m=a.B[j]^(M(1)<<k);
   if(!(m&P))m=a.B[j]|(M(1)<<(4+k));
   t.fit(m,f,6);
 }
}
string pretty(const Prediction& x){
 string p,q;int j=0;for(M m=x.mask;m;m&=m-1){
   int h=bit(m),v=x.t[j++];string& s=h<16?p:q;
   if(v>0&&!s.empty())s+="+";s+=to_string(v)+"*";
   if(h&1)s+="sign*";s+="x^"+to_string((h%16)/2+1);
 }
 return "("+p+")/("+to_string(x.s)+(q.empty()?"":"+"+q)+")";
}
struct Book{
 map<M,int> votes;
 void see(const Fit& f){if(f.err<=35)votes[f.rec.mask]++;}
 Dict select()const{
  vector<pair<int,M>> r;for(auto [m,n]:votes)if(n>=3)r.push_back({-n,m});sort(r.begin(),r.end());
  Dict sel;for(auto [n,m]:r)if(sel.size()<12)sel.push_back(m);return sel;
 }
};
Dict grow(const Dict& d){
 // Reuse a mask as-is, then mutate it using the original operations.
 // Add single products and multiply the entire numerator by x or |x|.
 Dict r;set<M> seen;
 auto add=[&](M m){if((m&P)&&cnt(m)<=MAX&&seen.insert(m).second&&r.size()<48)r.push_back(m);};
 for(M m:d)add(m);
 for(int i=0;i<2;i++)for(M m:d){
  if(m&0xc000)continue;
  M p=(m&P)<<2;if(i)p=((p&0x5555)<<1)|((p&0xaaaa)>>1);add((m&Q)|p);
 }
 for(int i=0;i<16;i++)for(M m:d){
  add(m|(M(1)<<i));add(m|(M(1)<<(i+16)));
 }
 return r;
}
Prediction answer(const Sample& s,const Task& t,const Msg& a,const Dict& dict){
 if(s.old<=Reject)return {};
 auto f=common(t,a);
 for(int k=0;k<48;k++)t.fit(k<(int)dict.size()?dict[k]:a.A[k%5],f,7+k);
 if(f.err<=Reject){f.rec.choice=1;return f.rec;}
 Prediction p{};p.choice=2;return p;
}
}
