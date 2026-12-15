#include <iostream>
#include <vector>
#include <algorithm>
#include <cassert>
using namespace std;
using I=__int128_t; using L=long long;
I up(I a,I b){assert(a>=0&&b>0);return a/b+(a%b!=0);}
void print(I n){if(n>=10)print(n/10);cout<<char('0'+n%10);}
int main(){
 L N,D,Q,H,c,m;cin>>N>>D>>Q>>H>>c>>m;
 assert(cin && m==192 && N==50000000);
 vector<L> h(m),w(m);for(auto &x:h)cin>>x;for(auto &x:w)cin>>x;
 assert(cin);
#ifdef NDEBUG
#error Assertions required
#endif
 vector<I> mass(m+1),moment(m+1);
 for(int i=m-1;i>=0;i--){mass[i]=mass[i+1]+w[i];moment[i]=moment[i+1]+I(w[i])*h[i];}
 auto step=[&](I v){
   assert(v>=0 && v<=I(H)*Q);
   int j=upper_bound(h.begin(),h.end(),v)-h.begin();
   I base=up(moment[j]-mass[j]*v,I(N)*D);
   I tail=up(I(c)*(I(H)*Q-v),I(N)*D*H);
   return v+base+tail;
 };
 I a=0,b=Q;
 for(L k=1;k<=N;k++){
   a=step(a);
   b=up(max(I(Q),a)+I(k)*step(b),k+1);
   assert(a<=I(5)*Q&&b<=I(5)*Q);
 }
 print(b);cout<<"\n";
}
