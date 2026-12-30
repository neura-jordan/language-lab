#include "identity.hpp"
using namespace grade;
int main(){
 Cert c;c.add({0,2},{1},-1,2);c.add({1,4});
 Base h{1,1,-1,0,1,3,0,0,1,-1,2,1}; // 3x+|x+1/2|-1/2
 // on left 2x-1, on right 4x
 c.s[0].p[0]=-1;c.s[1].p[0]=0;assert(original(c,h));c.s[0].p[2]++;assert(!original(c,h));c.s[0].p[2]--;
 c.s[0].a=-2;c.s[0].b=5;assert(!original(c,h));
 Cert d;d.add({0,3,0,3},{2,0,3,0,1}); // 3x/(2+x^2)
 Prediction v{};v.mask=1|(1u<<18);v.s=2;v.t[0]=3;v.t[1]=1;
 assert(replacement(d,v));v.t[0]=4;assert(!replacement(d,v));
 Cert t;t.add({0,2,-1},{1},0);t.add({0,2,1});v.s=1;v.mask=9;v.t[0]=2;v.t[1]=1;
 assert(replacement(t,v));v.mask=5;assert(!replacement(t,v));
 h.p=2;h.s=1;h.n=1;h.d=2;assert(!original(t,h));
 h.n=1;h.d=4;Cert p;p.add({0,3,0,-1},{1},-1,2);p.add({0,3,0,1},{1},1,2);p.add({0,3,0,-1});
 h.q=1;h.b=-1;h.k=-4;h.a=4;
 // 4x-4x |x^2-1/4|. Outside 5x-4x^3. Inside 3x+4x^3.
 p.s[0].p=p.s[2].p={0,5,0,-4};p.s[1].p={0,3,0,4};assert(original(p,h));
 h.b=1;assert(!original(p,h));
 cout<<"identity tests passed"<<endl;
}
