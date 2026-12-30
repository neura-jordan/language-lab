// Lossless 154-bit parity rank, followed by 7 event bits. The table stores
// the number of valid lexicographically earlier continuations at every 1.
#pragma once
#include <bits/stdc++.h>
#include <fcntl.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <gmpxx.h>
namespace codec {
using u64=uint64_t;using u128=unsigned __int128;
constexpr int H=154,K=11,NB=1024;
constexpr u64 size=102189625021179ULL, limbs=(1ULL<<44)-1;
struct V{u64 skip;unsigned short mul,add,next;};
struct Table{
 V step[400][1<<K]{};
 u64 count[H+1][120][3]{};
 int idx[H+1][120][3]{};
 int states=0;
 Table(){
  using cpp_int=mpz_class;
  int cut[H+1]{};
  cpp_int p=1;
  for(int j=1;j<=H;j++){
   cut[j]=cut[j-1];
   while(p<=(cpp_int(1)<<j)){cut[j]++;p*=3;}
  }
  for(int i=H;i>=0;i--){
   for(int a=cut[i];a<=i-i/3;a++)for(int run=0;run<=2;run++){
    auto& n=count[i][a][run];
    if(i==H)n=1;
    else {n=count[i+1][a][0];if(run<2)n+=count[i+1][a+1][run+1];}
    if(i%K==0&&n)idx[i][a][run]=++states;
   }
  }
  assert(states<400 && count[0][0][0]==size);
  for(int i=0;i<H;i+=K)for(int a=cut[i];a<=i-i/3;a++)for(int run=0;run<=2;run++){
   int id=idx[i][a][run];if(!id)continue;
   for(int x=0;x<(1<<K);x++){
    int s=x,t=run,b=a,m=1;u64 rank=0;
    for(int j=i+1;j<=i+K;j++){
     if(s%2){rank+=count[j][b][0];m*=3;s=3*s+1;t++;b++;}else t=0;
     s/=2;if(t>2||b<cut[j]||b>j-j/3)break;
     if(j==i+K&&idx[j][b][t]){
      assert(rank<count[i][a][run]&&s<65536&&m<65536);
      step[id][x]={rank,(unsigned short)m,(unsigned short)s,(unsigned short)idx[j][b][t]};
     }
    }
   }
  }
 }
};
inline const Table tab;
inline u64 encode(u64 l,u128 h,int j,bool mark){
 assert((h>>90)==0 && j>=176&&j<=227);
 u64 r=0;unsigned key=tab.idx[0][0][0];
 for(int k=0;k<14;k++){
  auto v=tab.step[key][l&2047];assert(v.next);r+=v.skip;key=v.next;
  u128 q=u128((l>>11)|(u64(h)<<53))*v.mul+v.add;
  assert(h<(u128(1)<<110));
  h=(h>>11)*v.mul+(q>>64);l=q;
 }
 assert(r<size);
 return (r<<7)+2*(j-176)+mark;
}
constexpr int N=2048;
struct Block {
 u64 a[N];int n=0;
 void flush(int k){
  if(!n)return;
  // Each 16-element group contains exactly 11 words on disk. Code 127
  // cannot be an event, so the all-ones record is unambiguous padding.
  while(n%16)a[n++]=limbs;
  u64 out[N*11/16+1]{};int off=0;
  for(int i=0;i<n;i++,off+=44){
   out[off/64]|=a[i]<<(off%64);
   if(off%64>20)out[off/64+1]|=a[i]>>(64-off%64);
  }
  char path[60];snprintf(path,sizeof(path),"work/%d.raw",k);
  int f=::open(path,O_WRONLY|O_CREAT|O_APPEND,0644);assert(f>=0);
  ssize_t bytes=off/8;
  assert(::write(f,out,bytes)==bytes);assert(!::close(f));n=0;
 }
};
struct Writer {
 Block b[NB];u64 tot=0;
 void record(u64 lo,u128 hi,int t,bool mark){
  u64 code=encode(lo,hi,t,mark);int k=code>>44;
  Block& x=b[k];x.a[x.n++]=code&limbs;tot++;
  if(x.n==N)x.flush(k);
 }
 void close(){for(int i=0;i<NB;i++)b[i].flush(i);}
};
}
