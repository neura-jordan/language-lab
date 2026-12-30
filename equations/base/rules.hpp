#pragma once
#include "model.hpp"
namespace nextlab{
struct Factor{
 int n,s; // number of x factors and sign on x<0
 Factor product(Factor z)const{return {n+z.n,s*z.s};}
};
struct Rule{
 string name;Factor w[4];int cost;
 Op apply(Op x,int i)const{return {x.p,x.s,x.q+w[i].n,x.b*w[i].s};}
};
vector<Rule> synthesize(){
 // Grow expressions over the raw coordinate X and the argument U of an
 // existing operator. Retain the shortest representative of each map.
 vector<Rule> r;
 set<array<int,4>> seen;
 auto offer=[&](Rule a){
  array<int,4> key;
  for(int i=0;i<4;i++){if(a.w[i].n>3)return;key[i]=a.w[i].s*a.w[i].n;}
  if(seen.insert(key).second)r.push_back(a);
 };
 for(int j=0;j<2;j++){
  Rule a;a.name=j?"U":"x";a.cost=1;
  for(int i=0;i<4;i++)a.w[i]=j?Factor{initial[i].p,initial[i].s}:Factor{1,-1};
  offer(a);
 }
 for(int cost=2;cost<=7;cost++){
  int before=r.size();
  for(int i=0;i<before;i++){
   if(r[i].cost+1==cost){
    auto a=r[i];a.name="abs("+a.name+")";a.cost++;
    for(auto& w:a.w)w.s=1;offer(a);
   }
   for(int j=0;j<=i;j++)if(r[i].cost+r[j].cost+1==cost){
    auto a=r[i];a.name="("+a.name+"*"+r[j].name+")";a.cost=cost;
    for(int k=0;k<4;k++)a.w[k]=a.w[k].product(r[j].w[k]);offer(a);
   }
  }
 }
 return r;
}
struct Language{
 Engine engine;
 vector<Rule> rules=synthesize();
 vector<Op> layer[4];
 void init(vector<int> learned){
  set<int> done;
  layer[0]=initial;for(Op op:initial)done.insert(op.key());
  for(int dep=1;dep<=3;dep++)for(auto op:layer[dep-1])for(int k:learned){
   int i=0;while(i<4&&(initial[i].p!=op.p||initial[i].s!=op.s))i++;
   assert(i<4);auto on=rules.at(k).apply(op,i);
   if(on.q<=3 && done.insert(on.key()).second)layer[dep].push_back(on);
  }
 }
 List infer(Pilot& d,int depth,bool exhaustive=false){
  engine.residual(d);List l;
  for(int k=0;k<=depth;k++){
   l.level=k;for(auto op:layer[k])engine.tryop(op,d,l);
   if(!exhaustive&&l.minloss()<=32)break;
  }
  assert(l.n);return l;
 }
};
// Development uses pilot readings only. A rule earns credit for covering
// an unexplained example within its known noise scale. No truth data enter.
vector<int> promote(Language& a,vector<Pilot>& rows){
 int n=rows.size(),m=a.rules.size();
 vector<unsigned char> hit[64];int tested=0;
 auto coverage=[&](Op op)->vector<unsigned char>& {
  auto& v=hit[op.key()];if(!v.empty())return v;
  v.resize(n);tested++;
  for(int i=0;i<n;i++){List l;a.engine.tryop(op,rows[i],l);v[i]=l.minloss()<=32;}
  return v;
 };
 for(auto& d:rows)a.engine.residual(d);
 vector<unsigned char> clear(n,0);
 for(auto o:initial){auto &v=coverage(o);for(int i=0;i<n;i++)clear[i]|=v[i];}
 cerr<<n<<" pilot problems of which "<<count(clear.begin(),clear.end(),0)<<" unexplained\n";
 vector<int> chosen;
 for(int round=0;round<3;round++){
  int high=0,win=-1;vector<unsigned char> best;
  for(int j=0;j<m;j++){
   auto u=clear;int gain=0;
   for(int f=0;f<4;f++){
    auto &v=coverage(a.rules[j].apply(initial[f],f));
    for(int k=0;k<n;k++)if(!u[k]&&v[k]){gain++;u[k]=1;}
   }
   int value=gain-10*a.rules[j].cost;
   cerr<<"round "<<round<<" rule "<<j<<" "<<a.rules[j].name<<" gained "<<gain<<" value "<<value<<"\n";
   if(value>high){high=value;best=u;win=j;}
  }
  if(win<0||high<n/50)break;
  chosen.push_back(win);clear=best;
  cerr<<"promoted "<<win<<" remaining "<<count(clear.begin(),clear.end(),0)<<"\n";
 }
 cerr<<tested<<" distinct pilot expressions\n";
 return chosen;
}
}
