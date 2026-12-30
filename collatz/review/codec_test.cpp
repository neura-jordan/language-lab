#include "rank.hpp"
using namespace std;
int main(){
 uint64_t x,y,z;int t,m;
 while(cin>>x>>y>>z>>t>>m)cout<<codec::encode(x,(codec::u128(z)<<64)+y,t,m)<<'\n';
}
