#include "arc.hpp"
#include <array>
#include <atomic>
#include <fstream>
#include <thread>

namespace coupled {
constexpr I M=160;
struct Trial {I index,a,t,q,l;};
struct Model {
    I g,n;
    std::array<I,M+1> e{};
    void load(const std::string &path) {
        std::ifstream src(path);
        e[0]=S;
        for(I j=M-1;j>=1;--j) {
            I idx,a,cost,raw;
            check(bool(src>>idx>>a>>cost>>e[j]>>raw));
            check(idx==j && e[j]>=e[j+1] && e[j]<=S-j*(S/M));
        }
    }
    Arc terms(Trial p,I i,I zB,I Q) const {
        const auto [j,a,t,q,overlap]=p;
        I z=j*(S/M), v=i*S/n, w=((i+1)*S+n-1)/n;
        Arc old=arc(n,i,z,g,a,t,q,overlap);
        const I k=old.k, G=S-g*a/S;
        if(k==0 || t==0)return old;
        // At the predicted x compare two globally valid proposals.
        I anchor=min(S,t*G/S);
        const I R0=min(S-k/2,up(W(S+2*G-k)*(S+2*G-k),8*G));
        const I U=max<I>(0,S-z*S/R0);
        I r=old.r,l=old.l;
        const I y=max<I>(0,a-v*(S-anchor)/S);
        const I Y=max<I>(0,Q-v);
        const I opt=(Y*U>0 ? min<I>(S,down(W(y)*S*S,W(Y)*U)) : S);
        // In the alternative survival estimate replace Y by Q-v.
        // The fourth-degree normalized expression is rounded upwards.
        I alt_r=S-down(W(g)*opt*a,S*S)+up(W(g)*opt*opt*U*Y,2*W(S)*S*S*S);
        I alt_l=up(W(g)*opt*v,S*S);
        if(alt_r>=S/20 && alt_r+alt_l<=200*S && alt_r+alt_l>k &&
           alt_r*S+alt_l*(S-anchor)<r*S+l*(S-anchor)) {
            r=alt_r;l=alt_l;
        }
        auto acceptable=[&](I b,I c) {
            return 0<b && b<=S && c>=0 && c<=2*S && W(r+l-k)*c<W(z)*(r+l);
        };
        I b=old.b,c=old.c;
        if(!acceptable(b,c)){r=old.r;l=old.l;}
        check(acceptable(b,c));
        // d=T/s <= x - K x^2 / [2(R+L d)]. Use a tangent and isolate d.
        const I R=G-g*zB/(3*S), L=up(W(g)*w,3*S);
        if(R>0) {
            for(I tau:{t, min(2*S,t+t/20),t-t/20}){
                const I den=S-up(W(k)*tau*tau*L,2*W(S)*S*S);
                if(den<=0)continue;
                I b1=up(W(S)*S-W(k)*tau,den);
                I c1=up(W(k)*tau*tau*R,2*W(S)*S*den);
                if(acceptable(b1,c1) && b1*anchor+c1*S<b*anchor+c*S) {
                    b=b1;c=c1;
                }
            }
        }
        check(acceptable(b,c));
        return {r,l,k,b,c,S+up(W(q)*c,S),S-up(W(q)*b,S)};
    }
    I solve(Trial p) const {
        auto [j,a,t,q,l]=p;
        I z=j*(S/M);
        check(0<=a && a<=S-z && 0<=t && t<=2*S && 0<=q && q<=99*S/100 && 0<=l && l<=S);
        I zB=0,Q=S*M;
        for(I u=j+1;u<=M;++u) zB=max(zB,down(W(j)*(a-e[u]),u-j));
        for(I u=0;u<j;++u)Q=min(Q,up(W(M)*(e[u]-a),j-u));
        Q=max<I>(0,Q);
        zB=min(S,zB);
        std::vector<Arc> choice;
        choice.reserve(n);
        for(I i=0;i<n;++i)choice.push_back(terms(p,i,zB,Q));
        std::vector<I> best(n+1);
        for(I i=1;i<=n;++i){
            I current=best[i-1],T=z*n/min(n,i+1);
            for(I k=1;k<=i;++k){
                I fee=choice[k-1].cost(T);
                if(k<n)fee=max(fee,choice[k].cost(T));
                current=max(current,best[i-k]+k*fee);
            }
            best[i]=current;
        }
        check(0<=best[n] && best[n]<=3*n*S);
        return best[n];
    }
};
}
int main(int argc,char**argv) {
    using namespace coupled;
    check(argc==3);
    const I threads=std::stoll(argv[2]);
    check(1<=threads && threads<=8);
    Model model;
    model.load(argv[1]);
    I rows,version;
    check(bool(std::cin>>model.g>>model.n>>rows>>version));
    check(model.g==7205000 && model.n==4096 && rows==M && version==1);
    std::array<Trial,M> proposals{};
    for(I j=M-1;j>0;--j) {
        Trial& p=proposals[j];
        check(bool(std::cin>>p.index>>p.a>>p.t>>p.q>>p.l) && p.index==j);
    }
    std::array<I,M> prices{};
    std::vector<std::thread> pool;
    std::atomic<I> next(1);
    for(I i=0;i<threads;++i)pool.emplace_back([&](){
        while(true){
            I j=next.fetch_add(1);
            if(j>=M)break;
            prices[j]=model.solve(proposals[j]);
        }
    });
    for(auto& t:pool)t.join();
    const I n=model.n;
    I prior=0;
    for(I j=M-1;j>0;--j) {
        const Trial p=proposals[j];
        I raw=up(W(S)*prices[j]+W(n)*p.q*j*prior,W(n)*(S+p.q*j));
        prior=min(model.e[j],max(p.a,raw));
        std::cout<<j<<' '<<p.a<<' '<<prices[j]<<' '<<prior<<' '<<raw<<'\n';
    }
    std::cerr<<"coupled coefficient "<<model.g<<"/"<<S<<" N "<<n<<" rows "<<M-1<<" edges "<<n*(n+1)/2*(M-1)<<'\n';
}
