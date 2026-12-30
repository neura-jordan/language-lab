// After unblinding, re-examine the lone case unique to matched messages.
// Explicit support-level interventions, with the original scoring routine.
#include "lab/synthesis.hpp"
#include <iomanip>
using namespace study;
Dict load(string dir,string arm){
 ifstream f(dir+"/"+arm+".log");assert(f);string s;Dict d;
 while(getline(f,s)){istringstream j(s);string name;M u;if(j>>name>>u&&name=="apply")d.push_back(u);}
 return d;
}
int main(){
 string path="results/blind";ifstream f(path+"/outcomes",ios::binary);
 assert(f);int i=-1;unsigned char r[10];
 for(int k=0;k<1000000;k++){get(f,r);if(r[2]==16){assert(i==-1);i=k;}}
 assert(i==320629);cout<<"unique zero-based row "<<i<<endl;
 ifstream input(path+"/samples",ios::binary);input.seekg(sizeof(Sample)*i);Sample a;get(input,a);
 Task t(a);auto s=t.sketches();string modes[]={"blank","solo","permuted","aligned"};
 auto score=[&](string mode,Dict d){
  Fit w=common(t,s);
  for(int k=0;k<int(d.size());k++)t.fit(d[k],w,7+k);
  cout<<mode<<" selected "<<pretty(w.rec)<<" error "<<setprecision(12)<<w.err<<" penalized "<<w.val<<" mask "<<w.rec.mask<<endl;
  return w.rec.mask;
 };
 M correct=262145;M distract[2]={131089,409};
 for(int j=0;j<4;j++){
  auto m=modes[j];Dict d=load(path,m);
  auto key=score(m,d);
  if(!j){d.push_back(correct);assert(score("blank+correct",d)==correct);continue;}
  assert(find(d.begin(),d.end(),correct)!=d.end());
  if(j<3){
    M v=distract[j-1];assert(key==v);auto z=find(d.begin(),d.end(),v);assert(z!=d.end());d.erase(z);
    score(m+"-competitor",d);
  }else{
    assert(key==correct);
    for(auto v:distract){
      auto e=d;e.push_back(v);assert(score("aligned+"+to_string(v),e)==v);
    }
    d.erase(find(d.begin(),d.end(),correct));score("aligned-correct",d);
  }
 }
}
