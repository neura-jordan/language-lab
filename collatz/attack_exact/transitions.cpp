// Independent enumeration by parity words, inverse residues and affine offsets.
#include "rank.hpp"
#ifdef NDEBUG
#error These tests require active assertions
#endif
using namespace std;
using codec::u64;
using codec::tab;
constexpr int n=154;
constexpr int k=11;
constexpr unsigned modulus11=1u<<k;
static_assert(codec::H==n && codec::K==k && codec::NB==1024);

int main() {
    // Count legal completions using exact powers, without the production cut table.
    mpz_class powers[156];
    powers[0]=1;
    for(int a=1;a<156;++a)powers[a]=3*powers[a-1];
    static u64 ways[156][156][3];
    u64 largest=0;
    for(int i=n;i>=0;--i) for(int a=0;a<=i;++a) {
        if((i && powers[a]<=(mpz_class(1)<<i)) || 3*a>2*i+2)continue;
        for(int t=0;t<3;++t) {
            u64 v=(i==n?1:ways[i+1][a][0]);
            if(i<n && t<2) {
                u64 extra=ways[i+1][a+1][t+1];
                assert(UINT64_MAX-v>=extra);
                v+=extra;
            }
            ways[i][a][t]=v;
            assert(tab.count[i][a][t]==v);
            largest=max(largest,v);
        }
    }
    assert(ways[0][0][0]==codec::size && codec::size<(1ULL<<47));
    set<int> ids;
    int entries=0,valid=0,max_m=0,max_c=0;
    for(int i=0;i<=n;i+=k)for(int a=0;a<=i;++a)for(int t=0;t<3;++t) {
        if(!ways[i][a][t])continue;
        int id=tab.idx[i][a][t];
        assert(0<id && id<400 && ids.insert(id).second);
        if(i==n)continue;
        u64 skip=0;
        bool seen[modulus11]={};
        // For each word, 2^11 T^11(x)=m*x+c. Since 3*683=1 mod 2048,
        // x=-c/m mod 2048 is recovered without simulating a starting value.
        for(unsigned word=0;word<modulus11;++word) {
            int b=a,r=t;
            unsigned m=1,c=0,inv=1;
            bool ok=true;
            for(int j=0;j<k;++j) {
                if((word>>(k-1-j))&1) {
                    ++b; ++r;
                    m*=3; c=3*c+(1u<<j); inv=683*inv%modulus11;
                } else r=0;
                int depth=i+j+1;
                if(r>=3 || 3*b>2*depth+2 || powers[b]<=(mpz_class(1)<<depth))
                    ok=false;
            }
            unsigned x=(-u64(c)*inv)%modulus11;
            assert(!seen[x] && (m*x+c)%modulus11==0);
            seen[x]=true;
            auto actual=tab.step[id][x];
            ++entries;
            if(!ok || !ways[i+k][b][r]) {
                assert(!actual.next);
                continue;
            }
            ++valid;
            int add=(m*x+c)/modulus11;
            assert(actual.skip==skip && actual.mul==m && actual.add==add);
            assert(actual.next && actual.next==tab.idx[i+k][b][r]);
            max_m=max(max_m,int(m)); max_c=max(max_c,add);
            skip+=ways[i+k][b][r];
        }
        assert(skip==ways[i][a][t]);
    }
    assert(ids.size()==size_t(tab.states));
    cout<<"states "<<ids.size()<<", transitions "<<entries<<", valid "<<valid
        <<", max multiplier "<<max_m<<", max offset "<<max_c<<", max count "<<largest<<'\n';
    // Legal synthetic code fields. Force a full 2048-record flush, padding
    // at every alignment, and both endpoints in the first and last buckets.
    for(u64 group=0;group<=(codec::size-1)>>37;++group) {
        codec::Block block;
        int count=104+group%16+(group==743?2048:0);
        u64 width=min<u64>(1ULL<<37,codec::size-(group<<37));
        if(group!=0 && group!=743)width=1ULL<<23;
        for(int j=count-1;j>=0;--j) {
            u64 local=j*(width-1)/(count-1);
            block.a[block.n++]=local*128+(j==count-1?103:j%104);
            if(block.n==codec::N)block.flush(group);
        }
        block.flush(group);
    }
}
