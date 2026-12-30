// Direct parity lifting audit of the FirstEvent filter. GNU C++17, OpenMP optional.
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <array>
using U=uint64_t; using W=__uint128_t;
struct Big {W lo; U hi;
 Big(W x=0,U h=0):lo(x),hi(h){}
 Big operator+(Big y)const{return {lo+y.lo,hi+y.hi+(lo+y.lo<lo)};}
 Big half()const{return {(lo>>1)|(W(hi)<<127),hi>>1};}
};
W half(W w){return w>>1;}
Big half(Big w){return w.half();}
W bottom(W w){return w;}
W bottom(Big w){return w.lo;}
template<class V> V triple(V z){return z+z+z;}
template<class V> V advance(V z,V p,int bit){
 if ((bottom(z)&1)!=unsigned(bit)) z=z+p;
 return half(bit?triple(z)+V(1):z);
}
struct Node {int i,a,t,child[2]; U f=0,g=0;};
std::vector<Node> dag; int H,D; int ids[180][180][3]; Big P[120]; W L[120];
bool stop(const Node& u){return u.i>=D || W(u.i+1)*u.f>=W(H+1-u.i)*u.g;}
void graph(){
 P[0]=1; L[0]=1;
 for(int a=1;a<120;a++){P[a]=triple(P[a-1]);L[a]=triple(L[a-1]);}
 int amin=0;
 for(int i=0;i<=H;i++){
  if(i)while(amin<119 && P[amin].hi<(i>=128?(U(1)<<(i-128)):0))++amin;
  if(i && i<128)while(P[amin].hi==0 && P[amin].lo<=(W(1)<<i))++amin;
  if(i>=128)while(P[amin].hi==(U(1)<<(i-128)) && P[amin].lo==0)++amin;
  for(int a=amin;a<=(2*i+2)/3;a++)for(int t=0;t<3;t++){
   int id=dag.size();ids[i][a][t]=id+1;dag.push_back({i,a,t,{-1,-1}});
  }
 }
 dag.at(0).f=1;
 for(Node &u:dag){
  if(u.i==H){u.g=1;continue;}
  for(int b=0;b<2;b++){
   if(b && u.t==2)continue;
   int v=ids[u.i+1][u.a+b][b?u.t+1:0]-1;
   if(v>=0){u.child[b]=v;dag[v].f+=u.f;}
  }
 }
 for(int i=int(dag.size())-1;i>=0;i--)for(int v:dag[i].child)
  if(v>=0)dag[i].g+=dag[v].g;
}
struct Count{
 U f=0,g=0,matched=0,same=0;int node=0;
};
struct Join {
 int dest,d,tail,bits; W inv;U mask;Count res;
 std::vector<uint32_t> head,next; std::vector<U> frac;
 std::vector<std::array<int,2>> kids;
 explicit Join(int id):dest(id),d(dag[id].i),tail(D-d),bits(H-D),inv(1),mask((U(1)<<tail)-1),head(U(1)<<bits,0),kids(dag.size()){
   assert(tail>=0&&tail<64&&H-d<128 && H-d<=83 && d<=154);
   res.node=id; W z=L[dag[id].a];for(int k=0;k<7;k++)inv*=2-z*inv;
   assert(z*inv==1 && dag[id].g<UINT32_MAX);
   next.reserve(dag[id].g);frac.reserve(dag[id].g);
 }
 unsigned bin(W s)const{return unsigned(s>>tail)&(head.size()-1);}
 // Generate the unique initial residue of each suffix by adding its next free bit.
 void suffix(int id,W v,W x){
   const Node &u=dag[id];
   if(u.i==H){
    W s=x*inv; unsigned i=bin(s);
    frac.push_back(U(s)&mask);next.push_back(head[i]);head[i]=++res.g;return;
   }
   for(int b=0;b<2;b++){
    int k=u.child[b];if(k<0||!dag[k].g)continue;
    W p=L[u.a-dag[dest].a];W y=x|(((v^W(b))&1)<<(u.i-d));
    suffix(k,advance(v,p,b),y);
   }
 }
 // For c, count suffixes in [c,c+2^tail) on the residue circle.
 void add(W v){
   W c=inv*v; unsigned i=bin(c),j=(i+1)&(head.size()-1); U t=U(c)&mask;
   U s=0,a=0;
   for(unsigned l=head[i];l;l=next[l-1])s+=frac[l-1]>=t;
   for(unsigned l=head[j];l;l=next[l-1])a+=frac[l-1]<t;
   res.matched+=a+s;res.same+=s;++res.f;
 }
 template<class V> void prefix(int id, V v,const V *powers){
   if(id==dest){add(bottom(v));return;}
   V p=powers[dag[id].a];auto kids0=kids[id];
   for(int b=0;b<2;b++)if(kids0[b]>=0)
     prefix(kids0[b],advance(v,p,b),powers);
 }
 Count go(){
   std::vector<char> ok(dag.size());ok[dest]=true;U expect=0;
   for(int id=dest-1;id>=0;id--){
    auto&u=dag[id];kids[id]={-1,-1}; if(stop(u))continue;
    for(int b=0;b<2;b++){
     int c=u.child[b];if(c>=0 && ok[c]){
      kids[id][b]=c;ok[id]=true;if(c==dest)expect+=u.f;
     }
    }
   }
   assert(ok[0]);suffix(dest,0,0);
   if(dag[dest].a<=77)prefix(0,W(0),L);else prefix(0,Big(0),P);
   assert(res.f==expect && res.g==dag[dest].g);
   return res;
 }
};
int main(int argc,char**argv){
 H=argc>1?atoi(argv[1]):178;D=argc>2?atoi(argv[2]):154;
 assert(4<=H&&H<=178&&D>=2&&D<=154&&0<H-D&&H-D<=24);
 graph(); std::vector<int> cut;
 for(auto &u:dag)if(u.f&&!stop(u))for(int c:u.child)if(c>=0 && dag[c].g && stop(dag[c]))cut.push_back(c);
 std::sort(cut.begin(),cut.end());cut.erase(std::unique(cut.begin(),cut.end()),cut.end());
 std::vector<Count> out(cut.size());
 #pragma omp parallel for schedule(dynamic)
 for(int j=0;j<(int)cut.size();j++){
  out[j]=Join(cut[j]).go();
  fprintf(stderr,"completed %d / %zu (group id)\n",1+j,cut.size());
 }
 printf("length,odd,tail,prefixes,suffixes,words,same_bin,next_bin,count\n");
 U w=0,n=0,p=0,q=0,z=0;
 for(auto &r:out){auto&u=dag[r.node];
  printf("%d,%d,%d,%lu,%lu,%lu,%lu,%lu,%lu\n",u.i,u.a,u.t,r.f,r.g,r.f*r.g,r.same,r.matched-r.same,r.matched);
  w+=r.f*r.g;n+=r.matched;p+=r.f;q+=r.g;z+=r.same;
 }
 assert(w==dag[0].g);
 printf("TOTAL,,,%lu,%lu,%lu,%lu,%lu,%lu\n",p,q,w,z,n-z,n);
}
