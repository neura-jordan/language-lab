// Independent, fixed-parameter computation of the 188-step lifted bound.
// g++ -O3 -std=c++17 confirm_188.cpp -lgmpxx -lgmp -o confirm_188
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <memory>
#include <tuple>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled.
#endif

using namespace std;
using Small = uint64_t;
using Value = unsigned __int128;
constexpr int H=188, P=1024, Half=P/2, Cut=144;
constexpr Small Scale=Small(1)<<48;
constexpr int bins(int i) { return 1+2*max(0,i-Cut); }

Small slack[H+1][H+1];
int displacement[H+1];

// Round each positive slack UP as a single rational number.
void prepare() {
    mpz_class num=1, base=1;
    int power=1;
    for (int i=0; i<=H; ++i) {
        displacement[i]=(power-1)/2;
        power=power*3%(2*P);
        mpz_class den=base;
        for (int a=0; a<=i; ++a) {
            if (den>num) {
                mpz_class z=(((den-num)<<48)+den-1)/den;
                assert(z>0 && z<=Scale);
                slack[i][a]=z.get_ui();
            }
            den*=3;
        }
        num*=998837;
        base*=500000;
    }
}

struct Fork {
    int even, odd, shift;
    Value leaves;
};
using Key=tuple<int,int,Small>;
map<Key,int> known[H];
map<tuple<int,int,int>,int> intern[H];
vector<Fork> nodes[H+1];
map<Small,int> terminals;
vector<Small> price{0};

// Search downward from the empty word. Then merge subtrees having equal
// actions on their children, even if the paths used different weights.
int build(int i, int a, int run, Small w) {
    if (!w || run==3) return 0;
    if (i==H) {
        auto [it, fresh]=terminals.emplace(w,int(price.size()));
        if (fresh) {
            price.push_back(w);
            nodes[H].push_back({0,0,0,1});
        }
        return it->second;
    }
    auto [entry,fresh]=known[i].emplace(Key(a,run,w),0);
    if (!fresh) return entry->second;
    int e=build(i+1,a,0,min(w,slack[i+1][a]));
    int o=build(i+1,a+1,run+1,min(w,slack[i+1][a+1]));
    if (!e && !o) return 0;
    int d=displacement[a];
    auto [it,create]=intern[i].emplace(make_tuple(e,o,d),int(nodes[i].size()));
    if (create) {
        Value count=nodes[i+1][e].leaves+nodes[i+1][o].leaves;
        assert(count < (Value(1)<<75));
        nodes[i].push_back({e,o,d,count});
    }
    return entry->second=it->second;
}

Small ceildiv(Small u, Small v) { return u/v+(u%v!=0); }

// Bin g=0 stores offset zero. Other offsets in units of 2^143
// are 2,3,4,6,8,12,..., so B in these same units is 2048.
Small offset(int g) {
    if (!g) return 0;
    return Small(2+(g-1)%2)<<((g-1)/2);
}
Small leaf(Small w,int g) {
    return ceildiv(2048*w,2048+offset(g)) + ceildiv(7*w,Small(1)<<33);
}

// When increasing depth i, the high child adds 2^i to the offset.
// The only retained bit below 2^i is the one at 2^(i-1).
int translated(int i,int g) {
    if (i<Cut) return 0;
    int top=(i>Cut && g>=bins(i)-2);
    return bins(i)+top;
}

struct Table {
    size_t width, volume;
    unique_ptr<Value[]> mem;
    Table(int i): width(bins(i)), volume(width*P*nodes[i].size()) {
        assert(volume*sizeof(Value) < (size_t(850)<<20));
        mem.reset(new Value[volume]);
        fill_n(mem.get(),width*P,Value(0)); // forbidden words
    }
    Value *row(size_t id,int g) { return mem.get()+(id*width+g)*P; }
};

// E and O are indexed by the state AFTER the next step. The unknown
// high bit simultaneously toggles bit 9 in both child state residues.
void combine(Table &next, Table &here, int i, int id) {
    const Fork &f=nodes[i][id];
    const int d=f.shift;
    for (int g=0; g<bins(i); ++g) {
        int k=translated(i,g);
        const Value *El=next.row(f.even,g), *Eh=next.row(f.even,k);
        const Value *Ol=next.row(f.odd,g),  *Oh=next.row(f.odd,k);
        Value *dest=here.row(id,g);
        for (int t=0; t<Half; ++t) {
            // y=2t. Then T(y)=t, T(y+2d+1)=3(t+d)+2.
            int u=(3*(t+d)+2)&(P-1);
            dest[2*t]=max(El[t]+Oh[u],El[t+Half]+Oh[u^Half]);
            // y=2t+1. Then T(y)=3t+2, T(y+2d+1)=t+d+1.
            int v=(3*t+2)&(P-1), z=(t+d+1)&(P-1);
            dest[2*t+1]=max(Ol[v]+Eh[z],Ol[v^Half]+Eh[z^Half]);
        }
    }
}

void number(Value v) {
    if (v>=10) number(v/10);
    cout << int(v%10);
}
int main() {
    static_assert(sizeof(unsigned long)>=8);
    prepare();
    for (auto &v:nodes) v.push_back({0,0,0,0});
    int root=build(0,0,0,Scale);
    Value leaves=nodes[0][root].leaves;
    assert(leaves && leaves<(Value(1)<<60) && leaf(Scale,0)<(Small(1)<<49));
    cout << "positive words "; number(leaves); cout << endl;
    size_t count=0, rows=0;
    for (int i=0; i<=H; ++i) {
        count+=nodes[i].size()-1;
        rows+=(nodes[i].size()-1)*bins(i);
    }
    cout << "subtree classes " << count << ", rows " << rows << endl;
    Table a(H);
    for (int id=1; id<int(price.size()); ++id)
        for (int g=0; g<bins(H); ++g) fill_n(a.row(id,g),P,Value(leaf(price[id],g)));
    size_t bytes=0;
    for (int i=H-1; i>=0; --i) {
        Table b(i);
        bytes=max(bytes,sizeof(Value)*(a.volume+b.volume));
        for (int id=1; id<int(nodes[i].size()); ++id) combine(a,b,i,id);
        a=move(b);
    }
    cout << "peak table bytes " << bytes << endl;
    cout << "root "; number(a.row(root,0)[0]); cout << endl;
}
