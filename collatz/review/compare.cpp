// Sort and compare all exact rank / time / event triples. Compress the
// first pass using a reversible gap code to limit temporary disk space.
#include "rank.hpp"
#include <omp.h>
using namespace std;
using codec::u64;
struct Bits{
 vector<u64> seq;size_t end=0;
 void add(u64 diff){
  size_t pos=end+(diff>>23);end=pos+24;
  while(seq.size()<end/64+2)seq.push_back(0);
  u64 t=((diff&8388607)<<1)|1;seq[pos/64]|=t<<(pos%64);
  if(pos%64>40)seq[pos/64+1]|=t>>(64-pos%64);
 }
 void compare(const vector<u64>& a){
  size_t pos=0;u64 prev=0;
  for(u64 r:a){
   size_t n=0;
   while(pos<end && !(seq[pos/64]>>(pos%64)&1)){pos++;n++;}
   assert(pos+24<=end);++pos;
   u64 t=seq[pos/64]>>(pos%64);
   if(pos%64>41)t|=seq[pos/64+1]<<(64-pos%64);
   pos+=23;prev+=(n<<23)+(t&8388607);assert(prev==r);
  }
  assert(pos==end);
 }
};
int main(int argc,char**argv){
 assert(argc==2);bool save=string(argv[1])=="save";assert(save||string(argv[1])=="test");
 omp_set_num_threads(6);double wall=omp_get_wtime();
 u64 all=0;vector<u64> tally(1024);
 #pragma omp parallel for schedule(dynamic,1) reduction(+:all)
 for(int k=0;k<1024;k++){
  string stem="work/"+to_string(k), raw=stem+".raw",bin=stem+".rice";
  ifstream in(raw,ios::binary|ios::ate);
  if(!in){assert((u64(k)<<37)>=codec::size);continue;}
  size_t len=in.tellg();assert(len&&len%88==0);
  vector<u64> input(len/8+1);in.seekg(0);in.read((char*)input.data(),len);assert(in);in.close();
  vector<u64> a;a.reserve(len*8/44);
  for(size_t pos=0;pos<len*8;pos+=44){
   u64 v=input[pos/64]>>(pos%64);
   if(pos%64>20)v|=input[pos/64+1]<<(64-pos%64);
   v&=codec::limbs;
   if(v!=codec::limbs){assert((v%128)<104 && ((u64(k)<<37)+(v>>7))<codec::size);a.push_back(v);}
  }
  // Four stable 11-bit passes in place of a comparison sort.
  vector<u64> b(a.size());
  for(int r=0;r<44;r+=11){
   unsigned cnt[2048]={};for(u64 x:a)cnt[(x>>r)&2047]++;
   unsigned t=0;for(auto& c:cnt){unsigned q=c;c=t;t+=q;}assert(t==a.size());
   for(u64 x:a)b[cnt[(x>>r)&2047]++]=x;a.swap(b);
  }
  for(size_t i=1;i<a.size();i++)assert((a[i]>>7)>(a[i-1]>>7));
  Bits bits;u64 prev=0;
  if(save){
   for(u64 v:a){bits.add(v-prev);prev=v;}
   bits.compare(a);
   ofstream out(bin,ios::binary);out.write((char*)&bits.end,8);
   out.write((char*)bits.seq.data(),8*bits.seq.size());out.close();assert(out.good());
  }else{
   ifstream f(bin,ios::binary|ios::ate);assert(f);size_t bytes=f.tellg();assert(bytes>=8&&bytes%8==0);
   f.seekg(0);f.read((char*)&bits.end,8);bits.seq.resize(bytes/8-1);
   assert(bits.seq.size()==bits.end/64+2);f.read((char*)bits.seq.data(),bytes-8);assert(f);
   bits.compare(a);
  }
  tally[k]=a.size();all+=a.size();
  assert(!remove(raw.c_str()));
 }
 assert(all==1820181220ULL);
 for(int k=0;k<1024;k++)if(tally[k])cout<<k<<" "<<tally[k]<<"\n";
 cout<<(save?"encoded":"matched")<<" "<<all<<" groups "<<count_if(tally.begin(),tally.end(),[](auto n){return n>0;})<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<" wall "<<omp_get_wtime()-wall<<endl;
}
