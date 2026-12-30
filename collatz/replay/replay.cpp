// Standalone reader for the 744 retained Rice streams, with no search/encoder headers.
// Reconstruct the starting number from the rank by single-bit lifting. A prefix
// is shared only as long as the next rank lies in its exact half-open interval.
#include <cassert>
#include <array>
#include <cstdint>
#include <vector>
#include <fstream>
#include <string>
#include <iostream>
#include <climits>
#include <cstring>
#include <omp.h>
#include <ctime>
using namespace std;
using u=uint64_t;using wide=unsigned __int128;
struct Num{ wide lo=0;u hi=0;
 inline void inc(Num n){wide v=lo+n.lo;hi+=n.hi+(v<lo);lo=v;}
 inline void tick(){wide v=(lo>>1)|(wide(hi&1)<<127);u h=hi>>1;
   if(lo&1){assert(hi<(u(1)<<63));v+=lo+1;h+=hi+(v<=lo);}
   lo=v;hi=h;
 }
 bool less(Num x)const{return hi<x.hi||(hi==x.hi&&lo<x.lo);}
};
constexpr int H=154;
Num pw[105],sh[155];
u mass[155][106][4];
u suffix(int i,int a,int r){
 if(r>=3||a>i-i/3||(i&&!sh[i].less(pw[a])))return 0;
 if(i==154)return 1;
 u &z=mass[i][a][r];if(z!=UINT64_MAX)return z;
 z=suffix(i+1,a,0)+suffix(i+1,a+1,r+1);return z;
}
struct State{Num x{},y{};u l=0,h=0;int a=0,t=0;};
struct F{u n=0,l=0,m=0,h=0;void add(const F& p){n+=p.n;l+=p.l;m+=p.m;h+=p.h;}};
constexpr int T=8;
F table[T][155][228][2];
u totals[744];
unsigned width(Num n){if(n.hi)return 192-__builtin_clzll(n.hi);if(u(n.lo>>64))return 128-__builtin_clzll(u(n.lo>>64));return 64-__builtin_clzll(u(n.lo));}
u replay(const string& path,int k,int tid,u all){
 ifstream in(path+"/"+to_string(k)+".rice",ios::binary|ios::ate);assert(in);
 size_t sz=in.tellg();in.seekg(0);vector<unsigned char> v(sz+16);
 in.read((char*)v.data(),sz);assert(in);in.close();
 u end;memcpy(&end,v.data(),8);assert(sz==8*(end/64+3));
 u pos=0,code=u(k)<<44,prior=0,n=0;
 auto bits=[&](){u b;memcpy(&b,&v[8+pos/8],8);return b>>(pos&7);};
 State st[155];int i=0;st[0].h=all;
 while(pos<end){
   u b=bits(),z=0;
   while(!b){pos+=56;z+=56;assert(pos<end);b=bits();}
   int a=__builtin_ctzll(b);z+=a;pos+=a+1;
   code+=(z<<23)+(bits()&8388607);pos+=23;
   u rank=code>>7;assert((!n||prior<rank)&&rank<all&&(code>>44)==u(k)&&(code&127)<104);
   prior=rank;++n;
   while(st[i].h<=rank)--i;
   State t=st[i];assert(t.l<=rank&&rank<t.h);
   while(i<H){
     u cut=t.l+suffix(i+1,t.a,0);
     bool bit=rank>=cut;
     if(bit)t.l=cut;else t.h=cut;
     if((t.y.lo&1)!=bit){t.x.inc(sh[i]);t.y.inc(pw[t.a]);}
     assert((t.y.lo&1)==bit);
     t.y.tick();t.a+=bit;t.t=bit?t.t+1:0;++i;
     assert(t.t<3&&sh[i].less(pw[t.a]));
     st[i]=t;
   }
   assert(t.l==rank&&t.h==rank+1&&t.x.hi<(1ul<<26)&&t.x.hi+t.x.lo!=0);
   assert(!(t.t==2&&(t.y.lo&1)) && !(t.t&&(t.y.lo&3)==3));
   int j=154;bool drop=false;
   for(;;){
     assert(j<=227);
     drop=t.y.less(t.x);
     if(drop||(t.y.lo&7)==7)break;
     ++j;t.y.tick();
   }
   assert(j>=176&&(!drop||j>178)&&2*(j-176)+!drop==int(code&127));
   auto& h=table[tid][width(t.x)][j][!drop];
   h.n++;h.l+=u(t.x.lo);h.m+=u(t.x.lo>>64);h.h+=t.x.hi;
 }
 assert(pos==end);return n;
}
int main(int argc,char**argv){
 assert(argc==5);
 string path=argv[1];int lo=stoi(argv[2]),hi=stoi(argv[3]),threads=stoi(argv[4]);
 assert(threads>=1&&threads<=T&&0<=lo&&hi<=744&&hi>lo);
 pw[0].lo=1;for(int i=1;i<=104;i++){pw[i]=pw[i-1];pw[i].inc(pw[i-1]);pw[i].inc(pw[i-1]);}
 for(int i=0;i<=154;i++){if(i<128)sh[i].lo=wide(1)<<i;else sh[i].hi=1ul<<(i-128);}
 memset(mass,255,sizeof(mass));u all=suffix(0,0,0);assert(all==102189625021179);
 double st=omp_get_wtime();int done=0;
 #pragma omp parallel for num_threads(threads) schedule(dynamic,1)
 for(int k=lo;k<hi;k++){
    totals[k]=replay(path,k,omp_get_thread_num(),all);
    #pragma omp critical
    {++done;if(done%24==0||done==hi-lo)cerr<<"buckets "<<done<<" wall "<<omp_get_wtime()-st<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;}
 }
 u n=0,m=0;for(int k=lo;k<hi;k++){n+=totals[k];cout<<"bucket "<<k<<" "<<totals[k]<<"\n";}
 for(int b=1;b<=154;b++)for(int j=0;j<=227;j++)for(int c=0;c<2;c++){
   F y;for(int k=0;k<threads;k++)y.add(table[k][b][j][c]);
   if(y.n){m+=y.n;cout<<"bin "<<b<<" "<<j<<" "<<c<<" "<<y.n<<" "<<y.l<<" "<<y.m<<" "<<y.h<<"\n";}
 }
 assert(n==m);cout<<"replayed "<<n<<endl;
}
