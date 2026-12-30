#include "world.hpp"
#include "identity.hpp"
#include "synthesis.hpp"
using namespace grade; using namespace testbed;
const string namesA[]={"frozen","blank","solo","permuted","aligned"};
bool baseline(const Base& v,const hidden::Equation& w){
 int key=((v.p*2+(v.s>0))*4+v.q)*2+(v.b>0);
 int truekey[]={17,18,21,22,43};
 return truekey[w.f]==key&&v.n*w.h==v.d*w.z&&v.a==w.linear&&v.h==w.square&&v.c==w.cubic&&v.k==w.jump;
}
int main(int argc,char** argv){
 assert(argc==5);int trial=stoi(argv[1]),n=stoi(argv[2]);string dir=argv[3];int start=stoi(argv[4]);
 ifstream lab(dir+"/labels",ios::binary),p[5];assert(lab);
 for(int j=1;j<5;j++){p[j].open(dir+"/"+namesA[j]+".bin",ios::binary);assert(p[j]);}
 ofstream flags(dir+"/outcomes",ios::binary),examples(dir+"/examples.tsv");
 examples<<"row\tfamily\tmethod\tsource\tmask\tlink\tstrict_win\n";
 int wins[5]{},shown[7][5][2]{};
 for(int i=start;i<start+n;i++){
  Base b;get(lab,b);int f=family(trial,i);Cert c=law(trial,i);
  bool ok=b.same&&(f==6?baseline(b,hidden::Equation((i%5)*200000+i/5,seeds[trial])):original(c,b));
  // This branch uses only the recorded estimates and response law. Context
  // equality was measured at generation for all 15 settings, including B(0).
  uint8_t hit=ok,changed=0,reject=0,source=0;M mask=0;
  flags.put(char(f));flags.put(char(b.same));wins[0]+=ok;
  for(int j=1;j<5;j++){
   Prediction u;get(p[j],u);assert(0<=u.choice&&u.choice<=2);
   if(u.choice==1)changed|=1<<j;
   if(u.choice==2)reject|=1<<j;
   bool solved=(u.choice==0&&ok)||(u.choice==1&&b.same&&f<6&&replacement(c,u));
   if(solved){
    hit|=1<<j;wins[j]++;
    int strict=j==4&&!(hit&15);
    if(u.choice==1&&shown[f][j][strict]++<12){
     examples<<i<<'\t'<<f<<'\t'<<namesA[j]<<'\t'<<int(u.source)<<'\t'<<u.mask<<'\t'<<pretty(u)<<'\t'<<strict<<'\n';
    }
   }
   if(j==4){source=u.source;mask=u.mask;}
  }
  flags.put(char(hit));flags.put(char(changed));flags.put(char(reject));flags.put(char(source));put(flags,mask);
 }
 flags.close();assert(flags);
 cout<<"scored "<<trial<<" "<<n<<" cases";for(int i=0;i<5;i++)cout<<" "<<namesA[i]<<"="<<wins[i];cout<<endl;
}
