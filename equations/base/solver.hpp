#pragma once
#include "shared.hpp"
namespace lab {
// The only terminals are the control x and measured displacement y.
// Multiply monomials, compress |x|^2=x^2, and charge two extra units
// of syntactic depth for a fold. Stop after a pure quadratic in y.
struct Atom{int x,y,a;};
struct Language{
 int n=0; Atom atom[18];
 Language(int maxCost,bool folds,bool mix,bool feedback){
  auto add=[&](int x,int y,int a){
   if(x+y+2*a<=maxCost&&(!a||folds))atom[n++]={x,y,a};
  };
  for(int y=0;y<=mix;y++){
   for(int a=0;a<=1;a++)for(int x=1;x<=5;x++)add(x,y,a);
  }
  if(feedback&&mix)add(0,2,0);
  assert(n<=15);
 }
};
struct Reading{double x,y,wt;};
struct Data{
 int n=0;Reading r[85];
 void push(double x,double y,int tier){
  r[n++]={x,y,double(1<<(2*tier))};
 }
};
struct Candidate{Link h;double score;};
struct Shortlist{
 static constexpr int size=12;
 int n=0;Candidate a[size];int visits=0;
 void add(const Link& h,double val){
  if(!isfinite(val)||(n==size&&val>=a[n-1].score))return;
  int i=n-1;
  for(int j=0;j<n;j++)if(!memcmp(&h,&a[j].h,sizeof(Link)))return;
  if(n<size)n++;
  while(i>=0&&a[i].score>val){if(i+1<size)a[i+1]=a[i];i--;}
  a[i+1]={h,val};
 }
};
double loss(const Link& h,const Data& d,double stop=1e99){
 double s=0;
 for(int i=0;i<d.n;i++){
  auto [x,y,w]=d.r[i];double e=(y-h.eval(x))*w;
  s+=e*e;
  if(s>stop)return s;
 }
 return s;
}
// No support patterns or named equations. Integer branch and bound over
// products of observed variables. Regularization stabilizes weak columns.
struct Search{
 double gram[17][17],R[17][17],inv[17],z[17];
 int n,limit,steps,t[18];double sigma,cap,pen;
 const Language& L;const Data& d;Shortlist& best;
 void store(double cost){
  Link h;int terms=0,mag=0;
  for(int j=0;j<n;j++)if(t[j]){
   auto [p,y,a]=L.atom[j];int v=t[j];
   if(!y)(a?h.f:h.p)[p]=v;
   else if(y==1)(a?h.g:h.q)[p]=v;
   else h.k=v;
   terms++;mag+=abs(v);
  }
  double cutoff=best.n==Shortlist::size?best.a[best.n-1].score:1e90;
  double score=loss(h,d,cutoff)+pen*(1.2*terms+.12*mag);
  if(score<cutoff)best.add(h,score);
  // Tighten only using measured-space scores. Large implicit gradients
  // can magnify the residual by more than an order of magnitude.
  if(best.n>=4)cap=min(cap, max(6.0*d.n*pen,best.a[3].score*12));
 }
 void dfs(int j,double remain){
  if(steps>=limit)return; ++steps; if(remain>cap)return;
  if(j<0){store(remain);return;}
  double c=R[j][n];
  for(int k=j+1;k<n;k++)c-=R[j][k]*t[k];
  double m=c*inv[j];
  int a=max(-9,min(9,int(nearbyint(max(-100.,min(100.,m))))));
  int b=m>=a?1:-1;
  // Try nearest integers first. A zero gets no complexity cost.
  for(int o=0;o<=36;o++){
   int v=a+b*((o+1)/2)*(o&1?1:-1);
   double e=c-R[j][j]*v,score=remain+e*e;
   if(score>cap)break;
   if(v<-9||v>9)continue;
   t[j]=v;dfs(j-1,score+(v!=0)*pen*.35);
   if(steps>=limit)break;
  }
 }
 Search(const Language& l,const Data& data,Shortlist& out,double sd,int maxsteps)
 :n(l.n),limit(maxsteps),steps(0),sigma(sd),pen(sd*sd),L(l),d(data),best(out){
  memset(gram,0,sizeof(gram));
  for(int u=0;u<d.n;u++){
   auto [x,y,w]=d.r[u];
   double powers[6]={1,x};
   for(int k=2;k<=5;k++)powers[k]=powers[k-1]*x;
   for(int k=0;k<n;k++){
    auto [p,v,a]=l.atom[k];
    z[k]=(a&&x<0?-1:1)*powers[p]*w*(v==0?1:v==1?-y:-y*y);
   }
   z[n]=y*w;
   for(int i=0;i<=n;i++)for(int j=i;j<=n;j++)gram[i][j]+=z[i]*z[j];
  }
  for(int i=0;i<n;i++)gram[i][i]+=.025*pen;
  for(int i=0;i<=n;i++){
   for(int j=i;j<=n;j++){
    double r=gram[i][j];
    for(int k=0;k<i;k++)r-=R[k][i]*R[k][j];
    if(i==j){R[i][i]=sqrt(max(r,1e-24));inv[i]=1/R[i][i];}
    else R[i][j]=r*inv[i];
   }
  }
  double lower=R[n][n]*R[n][n];
  cap=max(32.*d.n*pen,lower*1.8+8*pen);
  dfs(n-1,lower);out.visits+=steps;
 }
};
struct Plan{bool fold=true,mix=true,feedback=true,active=true;int mode=-1;};
Plan plan(string name){
 Plan p;
 if(name=="adaptive")return p;
 p.active=false;
 if(name=="fixed")return p;
 if(name=="inputs"){p.mix=p.feedback=false;return p;}
 if(name=="smooth"){p.fold=false;return p;}
 if(name=="linearY"){p.feedback=false;return p;}
 if(name=="cheap"){p.mode=0;return p;}
 if(name=="middle"){p.mode=1;return p;}
 if(name=="precise"){p.mode=2;return p;}
 throw runtime_error(name);
}
Shortlist discover(Plan p,const Data& d,double sd,int scale=1){
 Shortlist s;
 s.add(Link{},1e50);
 // Begin with raw powers, then allow previously excluded products.
 // "scale" splits the search allowance between pre- and post-measurement fits.
 auto run=[&](int depth,bool fold,bool mix,int b){
  Language lang(depth,fold,mix,p.feedback);
  Search r(lang,d,s,sd,b/scale);
 };
 run(5,false,false,96);
 if(p.fold)run(5,true,false,240);
 if(p.mix){
  run(5,false,true,540);
  if(p.fold){
   run(4,true,true,440);
   run(5,true,true,1150);
  }
 }
 return s;
}
constexpr int ID=30;
struct ProbeSet{
 array<Z,ID> coords{};int bin[65][ID]{},val[65][ID]{},n[65]{};
 ProbeSet(){
  RNG rng{0xf98ba351733e2b5dULL};
  for(int i=1;i<ID;i++){
   bool repeat;
   do{
    for(double& z:coords[i])z=(rng.pick(3)-1)*(i<18?1:.5);
    repeat=false;for(int j=0;j<i;j++)repeat|=coords[i]==coords[j];
   }while(repeat);
  }
  for(int j=0;j<65;j++){
   int idx[25];fill(idx,idx+25,-1);
   for(int i=0;i<ID;i++){
    int b=12+int(4*G[j](coords[i]));
    if(idx[b]<0)idx[b]=n[j]++;
    bin[j][i]=idx[b];val[j][idx[b]]=b-12;
   }
  }
 }
};
const ProbeSet S;
struct Answer{
 int g=-1;W a{},b{};
 Link link{};double score=0,margin=0;int visits=0,changed=0;
 array<int,4> probes{};
};
int identify(const double* y,int a,double sd){
 int choice=-1;double best=1e90;
 for(int j=0;j<65;j++){
  double sum[24]={};int cnt[24]={};
  for(int i=0;i<ID;i++){
   int k=S.bin[j][i];sum[k]+=y[i]-a;cnt[k]++;
  }
  // All zero-coordinate readings have known mean once the origin is rounded.
  double score=1.45*sd*sd*(S.n[j]-1);
  for(int i=1;i<S.n[j];i++)score-=sum[i]*sum[i]/cnt[i];
  if(score<best){best=score;choice=j;}
 }
 return choice;
}
double grid(int k){return k/64.;}
constexpr int initial[12]={-64,64,-55,55,-41,41,-27,27,-14,14,-5,5};
constexpr int fixed[4]={-60,60,-34,34};
constexpr int coarse[8]={-50,50,-36,36,-22,22,-9,9};
// Challenge the leading explanation where plausible alternatives disagree,
// discounting locations already visited. The decision uses only earlier data.
int query(const Shortlist& v,const Data& d,double sd){
 double top=-1;int idx=0;
 int use=min(v.n,5);
 double weights[5];
 for(int i=1;i<use;i++)weights[i]=1/(1+max(0.,v.a[i].score-v.a[0].score)/(10*sd*sd));
 for(int a=-63;a<=63;a+=3){
  if(a==0)continue;
  double x=grid(a),radius=1,res=0;
  for(int i=0;i<d.n;i++)if(d.r[i].wt==16)radius=min(radius,abs(x-d.r[i].x));
  if(radius<.015)continue;
  double y=v.a[0].h.eval(x);
  for(int i=1;i<use;i++){
   double delta=v.a[i].h.eval(x)-y;
   res+=min(delta*delta,sd*sd)*weights[i];
  }
  double score=(res+.0005*sd*sd)*min(1.,radius*14);
  if(score>top){top=score;idx=a;}
 }
 assert(idx!=0);return idx;
}
Answer solve(Meter& sensor,Plan p){
 Answer out;double obs[ID];
 for(int i=0;i<ID;i++)obs[i]=sensor(0,S.coords[i],0);
 int a=out.a[0]=int(round(obs[0]));out.b[0]=1;
 int g=out.g=identify(obs,a,sensor.sigma);
 Data d;
 auto read=[&](double x,int l){
  double y=sensor(0,G[g].at(x),l)-a;d.push(x,y,l);
 };
 double sd=sensor.sigma;
 // A common 72-unit slice measures the unknown one-dimensional link.
 if(p.mode>=0){
  int n=72>>p.mode;
  for(int i=0;i<n;i++)read(-1.+2.*i/(n-1),p.mode);
 }else{
  for(int k:initial)read(grid(k),2);
  for(int k:coarse)read(grid(k),0);
 }
 int j=0;
 for(int i=1;i<d.n;i++)if(abs(d.r[i].y)>abs(d.r[j].y)&&d.r[i].wt>=d.r[j].wt)j=i;
 // Acquire remaining context values at the origin and the strongest lever.
 // These two vectors determine the 30 quadratic coefficients by inversion.
 for(int k=1;k<15;k++){
  int r=out.a[k]=int(round(sensor(k,Z{},0)));
  double s=sensor(k,G[g].at(d.r[j].x),1);
  out.b[k]=int(round(clamp((s-r)/(abs(d.r[j].y)<1e-12?1e-12:d.r[j].y),-10000.,10000.)));
 }
 Shortlist v;Link before;
 if(p.mode<0){
  if(p.active){v=discover(p,d,sd,2);out.visits+=v.visits;before=v.a[0].h;}
  for(int i=0;i<4;i++){
   int a=p.active?query(v,d,sd):fixed[i];
   out.probes[i]=a;
   read(grid(a),2);
   if(p.active){
    for(int k=0;k<v.n;k++){
     auto& e=v.a[k];double diff=(e.h.eval(grid(a))-d.r[d.n-1].y)*16;e.score+=diff*diff;
    }
    sort(v.a,v.a+v.n,[](auto& l,auto& r){return l.score<r.score;});
   }
  }
 }
 assert(sensor.units==144);
 auto fit=discover(p,d,sd,p.active?2:1);out.visits+=fit.visits;
 if(p.active)for(int i=0;i<v.n;i++)fit.add(v.a[i].h,v.a[i].score);
 out.link=fit.a[0].h;out.score=fit.a[0].score/(sd*sd);
 out.margin=fit.n<2?1e12:(fit.a[1].score-fit.a[0].score)/(sd*sd);
 if(p.active)out.changed=memcmp(&out.link,&before,sizeof(Link))!=0;
 return out;
}
}
