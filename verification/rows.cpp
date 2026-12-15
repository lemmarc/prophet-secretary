#include "arc.hpp"
#include <array>
#include <atomic>
#include <thread>
constexpr I M=160;
struct Line {I j,a,t,q,l;};
struct Bound {I height,price;};

static Bound certify(Line r,I g,I n,I previous) {
    const auto [j,a,t,q,l]=r;
    const I z=j*(S/M);
    check(a>=0 && a<=S-z && q>=0 && q<=99*S/100 && l>=0 && l<=S && t>=0 && t<=2*S);
    std::vector<Arc> arcs;
    arcs.reserve(n);
    for(I k=0;k<n;++k)arcs.push_back(arc(n,k,z,g,a,t,q,l));
    std::vector<I> prices(n+1);
    for(I i=1;i<=n;++i) {
        const I T=z*n/min(n,i+1);
        I best=prices[i-1];
        for(I k=1;k<=i;++k) {
            I price=arcs[k-1].cost(T);
            if(k<n)price=max(price,arcs[k].cost(T));
            best=max(best,prices[i-k]+k*price);
        }
        prices[i]=best;
    }
    const I dp=prices[n];
    check(dp>=0 && dp<=3*n*S);
    I estimate=up(W(S)*dp+W(n)*q*j*previous,W(n)*(S+q*j));
    return {min(S-z,max(a,estimate)),dp};
}
int main(int argc,char**argv) {
    check(argc==4);
    I g=std::stoll(argv[1])*1000, n=std::stoll(argv[2]), threads=std::stoll(argv[3]);
    check((g==7137000 || g==7204000) && n==3072 && threads>0 && threads<=8);
    I gn,nn,m,f;
    check(bool(std::cin>>gn>>nn>>m>>f) && gn==7137000 && nn==3072 && m==M && f==1);
    std::array<Line,M> proposals{};
    I prior=0;
    for(I j=M-1;j>0;--j) {
        Line &p=proposals[j];
        check(bool(std::cin>>p.j>>p.a>>p.t>>p.q>>p.l) && p.j==j);
    }
    std::array<I,M> price{};
    std::vector<std::thread> pool;
    std::atomic<I> next(1);
    for(I t=0;t<threads;++t)pool.emplace_back([&](){
        while(true){
            I j=next.fetch_add(1);
            if(j>=M) break;
            price[j]=certify(proposals[j],g,n,0).price;
        }
    });
    for(auto& t:pool)t.join();
    prior=0;
    for(I j=M-1;j>0;--j) {
        const Line p=proposals[j];
        I estimate=up(W(S)*price[j]+W(n)*p.q*j*prior,W(n)*(S+p.q*j));
        prior=min(S-j*(S/M),max(p.a,estimate));
        std::cout<<j<<' '<<p.a<<' '<<price[j]<<' '<<prior<<' '<<estimate<<'\n';
    }
    std::cerr<<"row coefficient "<<g<<"/"<<S<<" N "<<n<<" rows "<<M-1<<" edges "<<n*(n+1)/2*(M-1)
             <<'\n';
}
