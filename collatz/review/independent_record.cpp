#include "rank.hpp"
// Independent verification of the finite first-event calculation.
// Build with g++ -O3 -march=native -fopenmp -std=c++17 independent.cpp -lgmpxx -lgmp -o independent
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <gmpxx.h>
#include <map>
#include <omp.h>
#include <parallel/algorithm>
#include <vector>
#include <sys/resource.h>
using namespace std;
using U = unsigned long;
using D = unsigned __int128;
static_assert(sizeof(U)==8);
constexpr int H=178, L=154, W=H-64, R=H-L, B=17;
constexpr D MASK=(D(1)<<W)-1, LENGTH=D(1)<<(L-64);
struct Num { U lo; D hi; };
Num operator+(Num x, Num y) {
    U lo=x.lo+y.lo;
    return {lo,x.hi+y.hi+(lo<x.lo)};
}
struct State {
    int i,a,t;
    U f=0, g=0;
    Num wt{};
    State *child[2]{};
} states[H+1][H+1][3];
struct Total { U n=0, l=0, m=0, h=0; };
constexpr int MAXTIME=512, THREADS=6;
codec::Writer wr[THREADS];
Total stats[THREADS][L+1][MAXTIME][2];
U prefix_n[THREADS]{}, hit_n[THREADS]{};
struct Jump { U mul, add; } jumps[2048];
static inline void event(Num x, int tid){
    U l=x.lo,m=x.hi,h=x.hi>>64;
    assert(x.hi || l>=2);
    // 16 exact jumps of 11 bits in three base-2^64 limbs.
    for(int i=0;i<16;i++){
        assert(h<(1UL<<56));
        auto j=jumps[l&2047];
        D p=D((l>>11)|(m<<53))*j.mul+j.add;
        D q=D((m>>11)|(h<<53))*j.mul+(p>>64);
        h=(h>>11)*j.mul+(q>>64); m=q; l=p;
    }
    for(int i=176;;i++){
        assert(i<MAXTIME);
        bool down=h<U(x.hi>>64) || (h==U(x.hi>>64)&&(m<U(x.hi) || (m==U(x.hi)&&l<x.lo)));
        if(down || (l&7)==7){
            int b=x.hi>>64?192-__builtin_clzl(U(x.hi>>64)):x.hi?128-__builtin_clzl(U(x.hi)):64-__builtin_clzl(x.lo);
            Total &out=stats[tid][b][i][!down];
            wr[tid].record(x.lo,x.hi,i,!down);++out.n; out.l+=x.lo; out.m+=U(x.hi); out.h+=U(x.hi>>64);
            if(i>=227){
                #pragma omp critical
                printf("late %d %d %lx%016lx%016lx %lx%016lx%016lx\n",i,!down,U(x.hi>>64),U(x.hi),x.lo,h,m,l);
            }
            return;
        }
        if(l&1){
            assert(h<(1UL<<62));
            D p=3*D(l)+1,q=3*D(m)+(p>>64);
            h=3*h+(q>>64); m=q; l=p;
        }
        l=(l>>1)|(m<<63); m=(m>>1)|(h<<63); h>>=1;
    }
}
vector<D> rightside;
unsigned index0[(1<<B)+1];
void join(Num x,int tid){
    // x = 1 + the weighted zeros of a prefix. Right entries are
    // negatives of weighted suffix zeros, scaled down by 2^64.
    D start=(x.hi+(x.lo!=0))&MASK;
    unsigned stripe=start>>(W-B);
    auto it=lower_bound(rightside.begin()+index0[stripe], rightside.begin()+index0[stripe+1], start);
    if(it==rightside.end()) it=rightside.begin();
    for(size_t j=0;j<rightside.size();++j){
        D d=(*it-start)&MASK;
        if(d>=LENGTH) break;
        event({-x.lo,d},tid);
        ++hit_n[tid];
        if(++it==rightside.end())it=rightside.begin();
    }
}
// Prefix recursion removes the last run of ones and the preceding zero.
struct P {State *s; Num x;};
struct S {State *s; D x; U off;};
vector<P> leftjobs;
vector<S> rightjobs;
template<bool queue> void prefix(State *s,Num x,int tid){
    if constexpr(queue){
        if(s->f<=100000){leftjobs.push_back({s,x});return;}
    }
    if(s->i==s->t){
        assert(s->f==1 && s->a==s->t);
        ++prefix_n[tid];
        join(x,tid); return;
    }
    State *q=states[s->i-s->t-1][s->a-s->t];
    x=x+q->wt;
    for(int t=0;t<3;t++)if(q[t].f)prefix<queue>(q+t,x,tid);
}
template<bool queue> void suffix(State *s,D x,U off){
    if constexpr(queue){
        if(s->g<=100000){rightjobs.push_back({s,x,off});return;}
    }
    if(s->i==H){
        rightside[off]=(-x)&MASK; return;
    }
    if(auto q=s->child[0]){suffix<queue>(q,x+s->wt.hi,off);off+=q->g;}
    if(auto q=s->child[1])suffix<queue>(q,x,off);
}
struct Task {State *r; vector<P> inputs; U n=0;};
vector<Task> plan(){
    for(U i=0;i<2048;i++){
        U x=i,a=1;
        for(int k=0;k<11;k++){
            if(x&1){x=3*x+1;a*=3;}
            x>>=1;
        }
        jumps[i]={a,x};
    }
    mpz_class m=mpz_class(1)<<192, pw=1, inv;
    bool allowed[H+1][H+1];
    for(int a=0;a<=H;a++){
        assert(mpz_invert(inv.get_mpz_t(),pw.get_mpz_t(),m.get_mpz_t()));
        for(int i=0;i<=H;i++){
            allowed[i][a]=pw>(mpz_class(1)<<i);
            mpz_class w=inv<<i;
            Num term; term.lo=w.get_ui(); w>>=64; term.hi=w.get_ui(); w>>=64; term.hi|=D(w.get_ui())<<64;
            for(int t=0;t<3;t++){
                State &s=states[i][a][t];s.i=i;s.a=a;s.t=t;s.wt=term;
            }
        }
        pw*=3;
    }
    states[0][0][0].f=1;
    for(int i=0;i<H;i++)for(int a=0;a<=i;a++)for(State &s:states[i][a]){
        if(!s.f)continue;
        for(int b=0;b<=1;b++)if(s.t+b<3 && allowed[i+1][a+b]){
            State *q=&states[i+1][a+b][b?s.t+1:0];
            s.child[b]=q; q->f+=s.f;
        }
    }
    vector<Task> tasks;
    map<State*,int> group;
    U total=0,np=0,ns=0,nedges=0;
    for(int i=H;i>=0;i--)for(int a=0;a<=i;a++)for(State &s:states[i][a]){
        if(!s.f)continue;
        if(i==H)s.g=1;
        for(auto q:s.child)if(q)s.g+=q->g;
        if(s.f>=s.g)continue;
        for(int b=0;b<=1;b++){
            State *q=s.child[b];
            if(!q || !q->g || q->f<q->g)continue;
            assert(q->i>=64);
            Num x{1,0};
            if(!b)x=x+s.wt;
            if(!group.count(q)){group[q]=tasks.size();tasks.push_back({q,{}});ns+=q->g;}
            Task &job=tasks[group[q]];
            job.inputs.push_back({&s,x});job.n+=s.f;
            total+=s.f*q->g;np+=s.f;++nedges;
        }
    }
    assert(total==states[0][0][0].g);
    printf("words %lu edges %lu groups %zu prefixes %lu suffixes %lu\n",total,nedges,tasks.size(),np,ns);
    sort(tasks.begin(),tasks.end(),[](auto &a,auto &b){return a.n*a.r->g>b.n*b.r->g;});
    return tasks;
}
int main(int argc,char **argv){
    setbuf(stdout,nullptr);
    omp_set_num_threads(THREADS);
    double t0=omp_get_wtime();
    auto jobs=plan();
    U np=0,nh=0,nwords=0;
    int j=0;
    for(auto &job:jobs){
        State *r=job.r;
        ++j;
        if(argc>1 && j<atoi(argv[1]))continue;
        if(argc>2 && j>atoi(argv[2]))break;
        leftjobs.clear();rightjobs.clear();
        rightside.resize(r->g);
        suffix<true>(r,0,0);
        for(P p:job.inputs)prefix<true>(p.s,p.x,0);
        #pragma omp parallel for schedule(dynamic,1)
        for(S w:rightjobs)suffix<false>(w.s,w.x,w.off);
        __gnu_parallel::sort(rightside.begin(),rightside.end());
        size_t z=0;
        for(int d=0;d<=(1<<B);d++){
            D key=D(d)<<(W-B);
            while(z<rightside.size()&&rightside[z]<key){
                assert(!z||rightside[z-1]<rightside[z]); ++z;
            }
            index0[d]=z;
        }
        assert(z==rightside.size());
        #pragma omp parallel for schedule(dynamic,1)
        for(P w:leftjobs)prefix<false>(w.s,w.x,omp_get_thread_num());
        U pcount=0,hcount=0;
        for(int u=0;u<THREADS;u++){pcount+=prefix_n[u];hcount+=hit_n[u];}
        assert(pcount-np==job.n);
        nwords+=job.n*r->g;
        struct rusage ru; getrusage(RUSAGE_SELF,&ru);
        printf("group %d split %d %d %d lists %lu %lu hits %lu running %lu words %lu wall %.2f cpu %.2f peak_KiB %ld\n",
            j,r->i,r->a,r->t,job.n,r->g,hcount-nh,hcount,nwords,omp_get_wtime()-t0,double(clock())/CLOCKS_PER_SEC,ru.ru_maxrss);
        np=pcount;nh=hcount;
    }
    for(int b=1;b<=L;b++)for(int i=0;i<MAXTIME;i++)for(int c=0;c<2;c++){
        Total out{};
        for(int u=0;u<THREADS;u++){
            auto x=stats[u][b][i][c];
            out.n+=x.n;out.l+=x.l;out.m+=x.m;out.h+=x.h;
        }
        if(out.n)printf("bin %d %d %d %lu %lu %lu %lu\n",b,i,c,out.n,out.l,out.m,out.h);
    }
    U n=0;for(auto& w:wr){w.close();n+=w.tot;}assert(n==nh && nh==1820181220UL);
    printf("done words %lu left %lu hits %lu\n",nwords,np,nh);
}
