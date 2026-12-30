#pragma once
#include "solver.hpp"
namespace nextlab {
using lab::S; using lab::ID;
constexpr int N=12,T=6,K=32,MaxOrder=4;
constexpr double mesh[N]={-1,1,-.88,.88,-.69,.69,-.46,.46,-.24,.24,-.049,.049};
constexpr double extra[T]={-.12,.12,-.57,.57,-.8,.8};
struct Op{
 int p,s,q,b; // u = x^p on the positive half, s|x|^p on the negative
             // v = x^q on the positive half, b|x|^q on the negative
 int key()const{return ((p*2+(s>0))*4+q)*2+(b>0);}
 bool operator==(Op o)const{return key()==o.key();}
};
const vector<Op> initial={{1,-1,0,1},{1,1,0,1},{2,1,0,1},{3,-1,0,1}};
double power(double x,int n){return n==0?1:n==1?x:n==2?x*x:x*x*x;}
struct Fraction{int n,d;double t;};
struct Hyp{
 Op op{};int a=0,b=0,c=0,k=0,r=0;
 double loss=1e100,t=0;
 double eval(double x)const{
  double z=abs(x),u=power(z,op.p)*(x<0?op.s:1),v=power(z,op.q)*(x<0?op.b:1);
  return x*(a+x*(b+x*c))+k*(v*abs(u-t)-(op.q?0:abs(t)));
 }
 double sensitive(double x)const{
  double z=abs(x),u=power(z,op.p)*(x<0?op.s:1),v=power(z,op.q)*(x<0?op.b:1);
  return abs(k*(v*(t>u?1:-1)-(op.q?0:(t>0?1:-1))));
 }
};
struct List{
 Hyp a[K];int n=0,work=0,level=0;
 double worst()const{return n==K?a[K-1].loss:1e90;}
 double minloss()const{return n?a[0].loss:1e90;}
 void add(Hyp h){
  if(h.loss>=worst())return;
  int i=min(n,K-1);n=min(K,n+1);
  while(i&&a[i-1].loss>h.loss){a[i]=a[i-1];--i;}
  a[i]=h;
 }
 void rank(){sort(a,a+n,[](const Hyp&l,const Hyp&r){return l.loss<r.loss;});}
};
struct Pilot{
 int g;W a{},b{};double y[N],res[N],p[3],norm=0,noise;
 int lever=0;int w=0;
 void measure(Meter& sensor){
  double obs[ID];
  for(int i=0;i<ID;i++)obs[i]=sensor(0,S.coords[i],0);
  a[0]=round(obs[0]);b[0]=1;
  g=lab::identify(obs,a[0],sensor.sigma);
  noise=sensor.sigma/16;
  for(int i=0;i<N;i++){
   y[i]=sensor(0,G[g].at(mesh[i]),2)-a[0];
   if(abs(y[i])>abs(y[lever]))lever=i;
  }
  for(int h=1;h<15;h++){
   a[h]=int(round(sensor(h,Z{},0)));
   double z=sensor(h,G[g].at(mesh[lever]),1)-a[h];
   b[h]=int(round(clamp(z/(abs(y[lever])<1e-12?1e-12:y[lever]),-1000.,1000.)));
   if(abs(b[h])<=31&&abs(b[h])>abs(b[w]))w=h;
  }
  assert(sensor.units==120);
 }
};
struct Region{
 double a[N],b[N],p[3],q[3],aa=0,ab=0,bb=0,ra=0,rb=0,rc=0;
 double l,h;int lo,hi;
};
struct Engine{
 vector<Fraction> frac;vector<Region> reg[64];
 double g11=0,g13=0,g33=0;
 void fit(double* a,double *p){
  double b0=0,b1=0,b2=0;
  for(int i=0;i<N;i++){
   double x=mesh[i],u=x*x;b0+=a[i]*x;b1+=a[i]*u;b2+=a[i]*x*u;
  }
  double det=g11*g33-g13*g13;
  p[0]=(b0*g33-b2*g13)/det;p[1]=b1/g13;p[2]=(b2*g11-b0*g13)/det;
 }
 double xp(double *p,double *q){return g11*p[0]*q[0]+g13*(p[0]*q[2]+p[2]*q[0]+p[1]*q[1])+g33*p[2]*q[2];}
 void residual(Pilot& d){
  fit(d.y,d.p);
  for(int i=0;i<N;i++){
   double x=mesh[i];
   d.res[i]=d.y[i]-x*(d.p[0]+x*(d.p[1]+x*d.p[2]));
   d.norm+=d.res[i]*d.res[i];
  }
 }
 int pos(double t)const{
  return lower_bound(frac.begin(),frac.end(),t,[](const Fraction&r,double v){return r.t<v;})-frac.begin();
 }
 Engine(){
  for(int i=0;i<N;i++){double u=mesh[i]*mesh[i];g11+=u;g13+=u*u;g33+=u*u*u;}
  for(int d=2;d<=64;d++)for(int a=1-d;a<d;a++)if(gcd(a,d)==1)frac.push_back({a,d,double(a)/d});
  sort(frac.begin(),frac.end(),[](auto a,auto b){return a.t<b.t;});
  for(auto op:initial)for(int q=0;q<=3;q++)for(int b:{1,-1})if(q||b==1){
   op.q=q;op.b=b;
   set<double> cuts={0,1};if(op.s<0)cuts.insert(-1);
   for(double x:mesh)cuts.insert(power(abs(x),op.p)*(x<0?op.s:1));
   for(auto it=next(cuts.begin());it!=cuts.end();++it){
    Region r{};r.l=*prev(it);r.h=*it;double t=(r.l+r.h)/2;
    r.lo=pos(r.l);r.hi=pos(r.h);if(r.lo==r.hi)continue;
    for(int i=0;i<N;i++){
     double z=abs(mesh[i]),u=power(z,op.p)*(mesh[i]<0?op.s:1);
     double v=power(z,q)*(mesh[i]<0?b:1),s=u>t?1:-1;
     r.a[i]=v*s*u;r.b[i]=-v*s-(q?0:(t>0?1:-1));
     r.aa+=r.a[i]*r.a[i];r.ab+=r.a[i]*r.b[i];r.bb+=r.b[i]*r.b[i];
    }
    fit(r.a,r.p);fit(r.b,r.q);
    r.ra=r.aa-xp(r.p,r.p);r.rb=r.ab-xp(r.p,r.q);r.rc=max(0.,r.bb-xp(r.q,r.q));
    reg[op.key()].push_back(r);
   }
  }
 }
 // For each possible ordering of the measured coordinates and a rational
 // parameter the feature is affine in that parameter. Remove the nuisance
 // polynomial, find the continuous optimum, then search adjacent rationals.
 void tryop(Op o,Pilot& d,List& out){
  out.work++;
  double e2=d.noise*d.noise;
  for(auto &r:reg[o.key()]){
   double yz=0,yt=0;
   for(int i=0;i<N;i++){yz+=r.a[i]*d.res[i];yt+=r.b[i]*d.res[i];}
   for(int k:{1,-1,2,-2,3,-3,4,-4,5,-5,6,-6,7,-7,8,-8,9,-9}){
    double b0=k*k*r.rb-k*yt,H=k*k*r.rc;
    double t=H>1e-11?clamp(-b0/H,r.l,r.h):(r.l+r.h)*.5;
    double c0=d.norm-2*k*yz+k*k*r.ra;
    double lower=c0+t*(2*b0+H*t);
    if(lower>out.worst()*e2+1e-9)continue;
    int last[3]={999,999,999};
    for(int trial=0;trial<3;trial++){
     double opt=trial==0?t:(trial==1?r.l:r.h);
     int v[3];bool same=true;
     for(int i=0;i<3;i++){
      v[i]=int(nearbyint(clamp(d.p[i]-k*(r.p[i]+opt*r.q[i]),-9.,9.)));
      same&=(v[i]==last[i]);
     }
     if(same)continue;
     copy(v,v+3,last);
     double err[3];for(int i=0;i<3;i++)err[i]=d.p[i]-k*r.p[i]-v[i];
     double den=k*k*r.bb,B=b0-k*xp(err,r.q);
     double m=den>1e-11?clamp(-B/den,r.l,r.h):t;
     double f=c0+xp(err,err);
     if(f+m*(2*B+den*m)>out.worst()*e2+1e-9)continue;
     int mid=pos(m);
     for(int direction:{-1,1}){
      int at=direction<0?mid-1:mid;
      for(int count=0;count<K&&at>=r.lo&&at<r.hi;count++,at+=direction){
       auto u=frac[at];double l=max(0.,(f+u.t*(2*B+den*u.t))/e2);
       if(l>=out.worst())break;
       if(trial==2){
        bool dup=true;
        for(int j=0;j<3;j++)dup&=v[j]==int(nearbyint(clamp(d.p[j]-k*(r.p[j]+t*r.q[j]),-9.,9.)));
        if(dup)break;
       }
       out.add({o,v[0],v[1],v[2],k,at,l,u.t});
      }
     }
    }
   }
  }
 }
};
}
