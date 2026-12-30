#include "synthesis.hpp"
using namespace study;
int main(int argc,char** argv){
 assert(argc==6);string train=argv[1],dir=argv[2],arm=argv[3];int n=stoi(argv[4]),np=stoi(argv[5]);assert(np==2304);
 assert(arm=="aligned"||arm=="permuted"||arm=="solo"||arm=="blank");
 string root=dir+"/"+arm;
 ifstream p(train+"/samples",ios::binary),x(dir+"/samples",ios::binary);
 ofstream o(root+".bin",ios::binary),log(root+".log"),trace(root+".tsv");
 assert(p&&x&&o&&log&&trace);
 double st=timer();
 vector<Sample> sample(np);vector<Msg> msg(np);vector<int> perm(np);
 mt19937_64 r(817924243u);iota(perm.begin(),perm.end(),0);
 for(int j=np-1;j>0;j--)swap(perm[j],perm[r()%(j+1)]);
 for(int i=0;i<np;i++){
   get(p,sample[i]);msg[i]=Task(sample[i]).sketches();
 }
 Book book;
 trace<<"row\tdonor\tprior_mask\tnew_mask\tsource\tchi2\taccepted\tformula\tA_masks\tB_masks\n";
 for(int i=0;i<np;i++){
  int j=arm=="permuted"?perm[i]:i;
  Task t(sample[i]);auto f=common(t,msg[i]);auto first=f;
  if(arm=="solo"||arm=="blank")independent(t,msg[i],f);
  else addmsg(t,msg[i],msg[j],f);
  if(arm!="blank")book.see(f);
  trace<<i<<'\t'<<(arm=="permuted"||arm=="aligned"?j:-1)<<'\t'<<first.rec.mask<<'\t'<<f.rec.mask<<'\t'<<int(f.rec.source)<<'\t'<<f.err<<'\t'<<(f.err<=35&&arm!="blank")<<'\t'<<pretty(f.rec)<<'\t';
  for(auto m:msg[i].A)trace<<m<<',';trace<<'\t';for(auto m:msg[i].B)trace<<m<<',';trace<<'\n';
 }
 Dict selected=book.select(),d=grow(selected);
 for(M v:selected)log<<"learned "<<v<<" "<<book.votes[v]<<" "<<names(v)<<'\n';
 for(M v:d)log<<"apply "<<v<<" "<<names(v)<<'\n';
 double start=timer();long long change=0,reject=0;
 for(int i=0;i<n;i++){
  Sample s;get(x,s);Prediction u{};
  if(s.old>Reject){Task t(s);auto a=t.sketches();u=answer(s,t,a,d);}
  put(o,u);change+=u.choice==1;reject+=u.choice==2;
 }
 o.close();assert(o);
 log<<setprecision(12)<<"finished "<<n<<" "<<start-st<<" "<<timer()-start<<" "<<change<<" "<<reject<<endl;
}
