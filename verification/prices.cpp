#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <thread>
#include <vector>
namespace pricing {
using Z=std::int64_t;
using Big=__int128_t;
using std::min;
using std::max;
constexpr Z S=1LL<<25, priceScale=1LL<<26, clockN=1LL<<17, mesh=S/clockN;
#ifndef COLS
#define COLS 512
#endif
constexpr int columns=COLS, boundX=384, boundPieces=1;
static_assert(columns==512||columns==1024);
constexpr Z lowest=S*3/5;
using Prices=std::array<Z,columns>;
void ensure(bool b,const char* msg){
    if(!b){std::cerr<<"invalid comparison "<<msg<<'\n';std::abort();}
}
Z ceil_pos(Z n,Z d){return (n+d-1)/d;}
Z high(Big n,Z d){return Z((n+d-1)/d);}
Z down(Z a,Z b){return (a*b)>>25;}
Z up(Z a,Z b){return (a*b+S-1)>>25;}
Z lower_ratio(Z a,Z b){return (a*S)/b;}
Z upper_ratio(Z a,Z b){return ceil_pos(a*S,b);}
Z positive(Z a){return max<Z>(0,a);}
int number(const char* s,int cap){
    int v=0;
    for(;*s;++s){ensure(*s>='0'&&*s<='9',"digits");v=v*10+(*s-'0');ensure(v<=cap,"cap");}
    ensure(v>0,"positive argument");return v;
}

// Integer primitives of step functions. raw integrates to denominator S^2.
struct Curve {
    std::vector<Z> a,integral;
    Curve():a(clockN+1),integral(clockN+1){}
    void seal(bool decreasing=true){
        for(Z k=0;k<clockN;++k){
            ensure((!decreasing||a[k]>=a[k+1])&&a[k]<=9*S&&a[k+1]>=0,"curve order");
            integral[k+1]=integral[k]+mesh*a[k];
        }
    }
    Z at(Z x)const{return a[x/mesh];}
    Z raw(Z x)const{return integral[x/mesh]+a[x/mesh]*(x%mesh);}
    Z top(Z x)const{return ceil_pos(raw(x),S);}
    Z bottom(Z x)const{return raw(x)/S;}
};
struct Certificate {
    Curve upper,lower,cost;
    Prices tariff,weights{},muLoss{}; Z inverse;
    Z lft,rgt,lift,pen,threshold,radius;
    Z minimum(Z x,Z y)const{
        Z v=cost.at(y);
        if(x<lft && y>=lft)v=min(v,cost.at(lft-1));
        return v;
    }
    Z supremum(Z x)const{
        return x<lft?max(cost.at(x),cost.at(lft)):cost.at(x);
    }
    // Upper U-mean for a density constant on each full price cell.
    void prepare(){
        if(!radius)return;
        for(Z i=radius;i<=columns-radius;++i){
            Big t=0;
            for(Z j=i-radius;j<i+radius;++j){
                Z a=j*(clockN/columns);
                t+=Big(upper.integral[a+clockN/columns]-upper.integral[a])*
                     (radius-(j<i?i-1-j:j-i));
            }
            Z avg=high(t*columns,S*radius*(radius+1));
            muLoss[i]=avg;
        }
    }
    Z delta,available,dom_j,minimumG;
    int X,parts;
    static Z harmonic(Z a,Z b){
        const Z t=a+b,d=a-b;
        const Z s2=d*d/t;
        const Z s4=s2*s2/t;
        const Z s6=s4*s2/t;
        return (t+1)/2-s2/3-s4/15-s6/35;
    }
    // The candidate bound must force more loss than the global allowance.
    Z prove_point(Z k,Z next,Z loss)const{
        Z a=next,b=upper.a[k];
        // First find the best sampled interval on each side, then test their sum.
        while(b-a>8){
            Z y=(a+b)/2;
            Z minleft=0,minright=0;
            for(Z j=0;j<k;j+=1024)
                minleft=max(minleft,upper.integral[k]-upper.integral[j]-
                              (k-j)*mesh*harmonic(y,upper.a[j]));
            for(Z j=clockN;j>k;j-=1024)
                minright=max(minright,upper.integral[j]-upper.integral[k]-
                               (j-k)*mesh*harmonic(y,upper.a[j]));
            if(minleft+minright>loss)a=y;else b=y;
        }
        return a;
    }
    // A second-moment comparison on a single dominating normalized profile.
    void prove_moment(){
        static_assert(CROSS==635);
        Curve H;
        Z maxarea=0;
        for(Z i=0;i<=clockN;++i){
            H.a[i]=max(upper.a[i],ceil_pos(maxarea,max<Z>(i,1)));
            maxarea=max(maxarea,(i+1)*upper.a[i]);
        }
        for(Z i=clockN;i>0;--i) H.a[i-1]=max(H.a[i-1],H.a[i]);
        H.seal();
        constexpr Z n=4096;
        const Z right=S*CROSS/1000;
        ensure(H.top(right)<4*S/5,"moment denominator");
        Z m0=0,m1=0,m2=0;
        for(Z i=0;i<n;++i){
            Z y=(i*lowest)/n;
            Z a=upper_ratio(S,S-H.top(lowest)+H.bottom(y));
            m0+=a;
            Z b=lower_ratio(S,S-H.bottom(right)+H.top(ceil_pos((i+1)*right,n)));
            m1+=b;
            Z c=upper_ratio(S,S-H.top(right)+H.bottom(i*right/n));
            m2+=up(c,c);
        }
        ensure(Big(lowest)*m0<Big(n)*S*S&&Big(right)*m1>Big(n)*S*S,"common crossing");
        dom_j=high(Big(right)*m2,n*S);
        ensure(10*dom_j<=19*S,"common moment");
    }
    Certificate(const char* heightfile,const char* pricefile,Z gamma,int nx,int parts_)
        :X(nx),parts(parts_){
        ensure(gamma==722100,"g");
        std::ifstream in(heightfile),prices(pricefile);
        std::array<Z,161> H{};
        H[0]=10000000;
        for(int i=159;i>0;--i){
            Z j,a,d,last;
            ensure(bool(in>>j>>a>>d>>H[i]>>last),"heights");
            ensure(j==i&&H[i]>=H[i+1]&&H[i]<=H[0],"heights order");
        }
        ensure(bool(prices>>lft>>rgt>>lift>>pen>>threshold>>radius),"inputs");
        ensure(0<lft && lft<rgt && rgt<1024 && lift>=0 && lift<=S &&
               pen>=0 && pen<=S/8 && threshold>=0 && threshold<=S &&
               radius>=0 && radius<=columns/4,"inputs range");
        lft*=S/1024;rgt*=S/1024;
        for(Z& v:tariff)ensure(bool(prices>>v)&&v>=0&&v<=3*priceScale,"tariff");
        std::string rest;
        ensure(!(prices>>rest)&&!(in>>rest),"trailing data");
        std::vector<Z> E(clockN+1);
        const Z den=clockN*10000000;
        for(Z i=0;i<=clockN;++i){
            Z j=min<Z>(159,i*160/clockN),r=i*160-j*clockN;
            Z num=H[j]*(clockN-r)+H[j+1]*r;
            E[i]=Z(Big(S)*num/den);
            upper.a[i]=high(Big(gamma)*den*S,1000000*den-gamma*num);
        }
        upper.seal();
        ensure(upper.a[0]<3*S,"upper profile bound");
        const Z budget=upper.integral.back()-S*S;
        ensure(budget>=0&&budget<S*S/16,"budget");
        delta=ceil_pos(budget,S);
        minimumG=gamma*S/1000000;
        lower.a[clockN]=minimumG;
        for(Z k=clockN;k>0;--k)lower.a[k-1]=prove_point(k,lower.a[k],budget);
        lower.seal();
        Big L=0,pref=0,pActual=0,pNominal=0;
        Z previous=9*S,minC=9*S;
        inverse=ceil_pos(1000000*S,gamma);
        for(Z i=0;i<=clockN;++i){
            Z v=tariff[min<Z>(columns-1,i/(clockN/columns))];
            // The first cell slopes slightly down to give a strict prefix buffer.
            if(i<clockN/columns)v-=i*4;
            ensure(v>=0,"weight");
            Z w=Z(Big(v)*upper.a[i]/priceScale);
            previous=min(w,previous);
            const Z extra=(i*mesh>=lft&&i*mesh<rgt)?lift:0;
            cost.a[i]=previous+extra;
            if(i<clockN){
                L+=Big(previous)*E[i];
                Z wu=upper_ratio(previous,upper.a[i]);
                Z wd=lower_ratio(previous,upper.a[i]);
                const Z cm=down(wd,lower.a[i])+extra;
                minC=min(minC,cm);
                // On a raised cell both prefix tests follow from this stronger one.
                if(extra)ensure(pActual>=Big(i)*i*cost.a[i],"tilted actual prefix");
                ensure(pNominal>=Big(i)*i*cost.a[i],"nominal prefix");
                pActual+=Big(2*i+1)*cm;
                pNominal+=Big(2*i+1)*cost.a[i];
                ensure(pref>=Big(i)*i*wu,"weighted prefix");
                pref+=Big(2*i+1)*wd;
                weights[i/(clockN/columns)]=max(weights[i/(clockN/columns)],wu);
            }
        }
        available=Z(L/(clockN*S));
        ensure(minC>=12*pen,"score coefficient");
        cost.seal(false);prepare();
        ensure(cost.top(S)<2*S,"primitive bound");
        prove_moment();
    }
};

// All samples use the physical coordinate W times the normalized length.
struct Section {
    const Curve &G;
    Z loEnd,hiEnd,loP,hiP,WX;
    int n;
    Section(const Curve& c,Z W,Z b,Z len,int count):G(c),
       loEnd(c.bottom(down(W,len))),hiEnd(c.top(up(W,len))),
       loP(lower_ratio(b,W)),hiP(upper_ratio(b,W)),WX(W*len),n(count){}
    Z lower_x(Z k)const{return WX*k/(S*n);}
    Z upper_x(Z k)const{return ceil_pos(WX*k,S*n);}
    Z high_h(Z k)const{
        Z den=S-up(hiP,hiEnd-G.bottom(lower_x(k)));
        ensure(den>S/5,"upper denominator");
        return upper_ratio(S,den);
    }
    Z high_s(Z k)const{
        return S-down(loP,positive(loEnd-G.top(upper_x(k))));
    }
};
struct Enclosure {Z lo,hi;};
struct Row {
    Prices charges{};
    Z hint=0,used=0,calls=0,rootwidth=0;
};
struct EnvelopeBlock{
    Z mass=0,ep=0,tail=0,cut=0;
    std::array<Z,boundX+1> add{},subtract{};
};

struct Solver{
    const Certificate& c;
    Z grid;
    int n;
    std::array<Z,boundX+1> h{},F{},Fb{},Flow{},hm{};
    std::array<EnvelopeBlock,boundPieces> piece{};
    Row out;
    Z R0=0,R1=0;
    Solver(const Certificate& in,Z unit):c(in),grid(unit),n(in.X){}
    double proposal(Z W,Z b)const{
        double w=double(W)/S, p=double(b)/W;
        auto primitive=[&](double x){return c.upper.raw(Z(x*S))/double(S*S);};
        // Simpson's rule is a search heuristic only.
        double l=.60;
        for(int it=0;it<5;++it){
            double a=0,m=0,z=l*w,top=primitive(z);
            for(int i=0;i<=36;++i){
                double h0=1./max(.125,1.-p*(top-primitive((i/36.)*z)));
                double factor=(i==0||i==36)?1.:(i%2?4.:2.);
                a+=factor*h0;
                m+=factor*h0*h0;
            }
            double df=1.+l*(b/double(S))*m*c.upper.at(Z(z*S))/(108.*S);
            l=std::clamp(l+(1.-l*a/108.)/df,.60,1.);
        }
        ensure(.60<=l&&l<=1.,"proposal");return l;
    }
    Enclosure crossing(Z W,Z b){
        const Z trial=Z(proposal(W,b)*S);
        Section p(c.upper,W,b,trial,2*n);
        Z hi=0,lo=0;
        for(int k=0;k<=n;++k){
            hi+=p.high_h(2*k)*((k==0||k==n)?1:2);
            if(k<n)lo+=lower_ratio(S,p.high_s(2*k+1));
        }
        const Z lowIntegral=Z(Big(lo)*trial/(n*S));
        const Z highIntegral=high(Big(hi)*trial,2*n*S);
        // On the entire crossing region phi'(l) >= 1 + b*g*lowest.
        Z derivative=S+down(down(b,c.minimumG),lowest);
        Z L=max(lowest,trial-upper_ratio(positive(highIntegral-S),derivative));
        Z U=min(S,trial+upper_ratio(positive(S-lowIntegral),derivative));
        ensure(L<=U,"crossing");
        out.rootwidth=max(out.rootwidth,U-L);
        return {L,U};
    }

    Prices estimate(Z lscore,Z W){
        ++out.calls;
        const Z b=positive(lscore-R1),bUpper=W-R0;
        const auto [L,U]=crossing(W,b);
        const Section low(c.upper,W,b,L,2*n),hi(c.upper,W,b,U,n);
        Z jx=0,ma=0;
        Z Fmin=c.cost.bottom(down(W,L));
        Z jumpLo=-1,jumpHi=-1,bump=0;
        const Z jump=c.lft;
        const Big numerator=Big(jump)*S*n;
        if(c.lift && jump*S<W*U){
            if(jump*S<W*L)jumpLo=Z(numerator/(W*L));
            jumpHi=Z(numerator/(W*U));
            bump=ceil_pos(up(up(c.lift,W),L),8*n);
        }
        for(int k=0;k<=n;++k){
            h[k]=hi.high_h(k);
            F[k]=c.cost.bottom(hi.lower_x(k));
            jx+=up(h[k],h[k])*((k==0||k==n)?1:2);
            if(k<n){
                hm[k]=low.high_s(2*k+1);
                Fb[k]=positive(Fmin-c.cost.top(low.upper_x(2*k+1))-(k==jumpLo?bump:0));
                Z v=lower_ratio(S,hm[k]);
                ma+=down(down(v,v),Fb[k]);
                // Right endpoint lower values for the possible negative part.
                Flow[k]=c.cost.bottom(low.lower_x(2*k));
            }
        }
        Z j=min(c.dom_j,high(Big(U)*jx,2*n*S));
        Z M=Z(Big(L)*ma/(n*S));
        ensure(j>=S,"j");
        Z cut=max(lowest,L-up(up(bUpper-b,c.upper.at(0)),c.dom_j));
        Z beta=up(bUpper,c.upper.at(down(W,cut)));
        Z D=S+up(beta,j);
        Z A=lower_ratio(S+beta,D);
        Z eps=up(up(W-lscore,c.supremum(down(lscore,cut))),upper_ratio(j-S,S+down(beta,j)));
        Z base=c.cost.top(up(W,U))-down(A,M)+eps;
        // Score-pair redistribution: k (2R-w)(threshold-w)_+ .
        auto score=[&](Z x){
            const Z p=positive(c.threshold-x),z=2*R1-x;
            if(z>=0)return up(c.pen,up(z,p));
            return -down(c.pen,down(-z,p));
        };
        base+=max(score(lscore),score(W));
        Prices result{};
        // True density q is bounded below on active support by prefix moments.
        // The bUpper profile has a crossing no larger than U.
        std::array<Z,boundX+1> Jplus{},h2{};
        const Section dom(c.upper,W,bUpper,U,n);
        const bool bounded=S-up(dom.hiP,dom.hiEnd)>S/5;
        if(bounded){
            for(int i=0;i<=n;++i){
                const Z v=dom.high_h(i);
                h2[i]=up(v,v);
                if(i>0)Jplus[i]=Jplus[i-1]+h2[i-1]+h2[i];
            }
        }
        Z jlow=S,betalo=0,trueUpper=S,mlow=0;
        const Z full=up(upper_ratio(b,W),c.delta);
        if(b){
            ensure(c.parts==1,"one-pass");
            auto& s=piece[0];
            Z cg=down(b,c.minimumG),ell=S,shift=full;
            for(int k=0;k<3;++k){
                shift=up(full,upper_ratio(j,S+down(cg,j)));
                ell=min(S,U+shift);
                cg=down(b,c.lower.at(up(W,ell)));
            }
            // shift is used with the PREVIOUS c-minus. It already bounds ell-L0.
            shift=min(shift,S-L);
            Z cap0=up(b,c.upper.at(down(W,L)));
            const Z rb=min(full,up(cap0,shift));
            ensure(rb<S/12,"tail");
            const Z ht=upper_ratio(S,S-rb);
            const Z at=up(W,ell);
            Z Jm=0,Mm=0,Nm=0,var=0,Kplus=0;
            std::array<Z,boundX> qtail{};
            for(int k=0;k<=n;++k){
                Kplus+=up(up(h[k],h[k]),h[k])*((k==0||k==n)?1:2);
                if(k<n){
                    const Z u=max(S,lower_ratio(S,hm[k]+full)),v=down(u,u);
                    Jm+=v;var+=down(u-S,u-S);Mm+=down(v,Fb[k]);
                    const Z q0=lower_ratio(S,hm[k]);
                    Nm+=down(down(down(q0,q0),q0),Fb[k]);
                    qtail[k]=lower_ratio(S,low.high_s(2*k+2));
                }
            }
            const Z jl=max({S,Z(Big(L)*Jm/(S*n)),lower_ratio(S,ell),2*S-ell+Z(Big(L)*var/(S*n))});
            const Z ml=Z(Big(L)*Mm/(S*n)),nl=Z(Big(L)*Nm/(S*n));
            const Z ku=high(Big(U)*Kplus,2*n*S);
            jlow=jl;betalo=cg;trueUpper=ell;mlow=ml;
            ensure(jl<=j&&ml<=4*S&&nl<=20*S&&ku<=25*S,"bounds");
            const Z u0=lower_ratio(down(beta,M),D); ensure(u0<=2*S,"u-bound");
            const Z net=positive(nl-up(u0,ku));
            const Z fmin=down(W,c.minimum(down(W,L),at));
            const Z fmax=up(W,c.supremum(down(W,L)));
            const Z ht2=up(ht,ht);
            const Z gain=2*down(cg,net)+lower_ratio(down(fmin,jl-S),S+beta)-up(ht2,u0)-
                         ceil_pos(up(up(shift,ht2),fmax),2);
            // A preliminary upper for the e that will be used, not an approximation of it.
            const Z div=ht+up(cg,j);
            const Z ep=min({S,lower_ratio(2*net,j),lower_ratio(positive(gain),div)});
            Z sumR=0;
            const int stride=4;
            for(int i=0;i<n;i+=stride){
                const int k=min(i+stride,n);
                // On [L*i/n,L*k/n] bound h0 using U and x=L*i/n.
                // the scaled point comparison is not assumed, use explicit L*i/n.
                Z den=S-up(hi.hiP,hi.hiEnd-c.upper.bottom(low.lower_x(2*i)));
                ensure(den>S/5,"quadratic denominator");
                Z hp=upper_ratio(S,den),ha=upper_ratio(S,den-rb);
                Z q=qtail[k-1];
                Z dx=Fmin-c.cost.top(low.upper_x(2*k));
                Z bracket=dx>=u0?positive(ep-2*down(q,dx-u0)):ep+up(2*hp+ha,u0-dx);
                sumR+=(k-i)*high(Big(up(up(hp,hp),ha))*bracket,S);
            }
            Z rem=high(Big(L)*sumR,n*S);
            // [L,U] covers any short final piece of the true nominal support.
            const Z den=S-up(hi.hiP,hi.hiEnd-c.upper.bottom(low.lower_x(2*n)));
            ensure(den>S/5,"last quadratic denominator");
            Z hp=upper_ratio(S,den),ha=upper_ratio(S,den-rb);
            rem+=up(U-L,high(Big(up(up(hp,hp),ha))*(ep+up(2*hp+ha,u0)),S));
            const Z adjusted=gain-high(Big(up(cap0,rb))*rem,S);
            const Z e=adjusted>=0 ? min(ep,lower_ratio(adjusted,div)) :
                                      -upper_ratio(-adjusted,S+down(cg,jl));
            ensure(e>=-200*S,"debit");
            s.mass=up(full,upper_ratio(S+beta,S+down(beta,jl)));
            s.cut=W*U;
            s.ep=U;
            s.tail=L;
            s.add[0]=0;s.subtract[0]=0;
            Z last=0;
            const Z f=c.cost.top(up(W,U));
            for(int k=0;k<=n;++k){
                Z current=up(up(h[k],h[k]),positive(2*up(h[k],positive(f-u0-F[k]))-e));
                if(k>0)s.add[k]=s.add[k-1]+current+last;
                if(k>0 && k==jumpHi+1){
                    const Z m=up(up(h[k-1],h[k-1]),h[k-1]);
                    const Z correction=ceil_pos(up(up(W,U),c.lift),4*n);
                    s.add[k]+=4*up(m,correction);
                }
                last=current;
                if(k<n){
                    const Z absent=u0+Flow[k]-f;
                    const Z q=qtail[k];
                    const Z highh=h[0];
                    const Z deduct=absent>=0?down(down(q,q),positive(e+2*down(q,absent))):
                               down(down(q,q),positive(e-2*up(highh,-absent)));
                    s.subtract[k+1]=s.subtract[k]+deduct;
                }
            }
        }
        // Endpoint comparison (the derivative term Q at the actual d,f).
        Z saved=0,charge=0;
        const Z center=down(W,cut)/(S/columns),radius=c.radius;
        if(radius && center>=radius && center<=columns-radius && b){
            Z jhi=c.dom_j;
            if(bounded)jhi=min(jhi,high(Big(U)*Jplus[n],2*n*S));
            const Z loss=up(jhi,positive(c.cost.top(up(W,L))-c.cost.bottom(down(lscore,cut))));
            const Z mu=positive(mlow-loss);
            const Z den=S+up(beta,jhi);
            const Z a=lower_ratio(down(bUpper,down(jlow-S,mu)),up(den,den));
            charge=up(a,positive(c.muLoss[center]-c.upper.at(down(W,cut))));
            saved=down(a,c.delta);
        }
        for(int jcol=0;jcol<columns;++jcol){
            Z total=0;
            const Z left=jcol*(S/columns),right=left+S/columns;
            for(int part=0;part<(b?c.parts:0);++part){
                const auto& s=piece[part];
                if(left*S>s.cut)continue;
                const Z limit=min<Z>(n,ceil_pos(right*n*S,W*s.ep));
                const Z first=min<Z>(n,left*n*S/(W*s.tail));
                const Z pos=high(Big(s.ep)*s.add[limit],2*n*S);
                const Z neg=Z(Big(s.tail)*s.subtract[first]/(n*S));
                total+=up(s.mass,positive(pos-neg));
            }
            Z density=c.inverse;
            if(left*S<=W*trueUpper){
                Z Jp=c.dom_j;
                if(bounded && lscore){
                    Z y=min(U,upper_ratio(right,lscore));
                    Z k=y*n/U;
                    // Trapezoids on complete cells and left rule on the last partial one.
                    Jp=min(Jp,high(Big(U)*Jplus[k]+2*Big(y*n-k*U)*h2[k],2*n*S));
                }
                Z aj=high(Big(Jp)*(S+betalo),S+down(betalo,max(jlow,Jp)));
                if(right*S<=lscore*cut)density=c.inverse-S+aj;
                else density=c.inverse-S+max(S,aj);
            }
            const Z weight=c.weights[jcol];
            Z on=base+ceil_pos(total,c.parts)+up(c.delta,up(weight,density));
            const Z unused=up(c.delta,up(weight,c.inverse));
            const Z edge=radius-(jcol<center?center-1-jcol:jcol-center);
            Z gain=(saved && edge>0)?saved*columns*edge/(radius*(radius+1)):0;
            result[jcol]=max({unused,base,on+charge-gain});
        }
        return result;
    }
    void bound(Z left,Z right){
        if(right<=left)return;
        Prices prices=estimate(left,right);
        bool wins=false;
        for(int j=0;j<columns;++j){
            if(prices[j]>out.charges[j]){wins=true;break;}
        }
        if(wins&&right-left>grid){
            const Z mid=left+grid*((right-left)/(2*grid));
            ensure(left<mid&&mid<right,"split");
            if(mid<=out.hint){bound(mid,right);bound(left,mid);}
            else{bound(left,mid);bound(mid,right);}
            return;
        }
        out.used+=(right-left)/grid;
        if(wins){
            if(prices[columns/3]>out.charges[columns/3])out.hint=left;
            for(int j=0;j<columns;++j)out.charges[j]=max(out.charges[j],prices[j]);
        }
    }
    Row run(Z lo,Z hi,Z suggested){
        out={};
        R0=lo;R1=hi;
        const Z k=std::clamp(suggested,lo,S-grid);
        out.hint=k;
        bound(k,k+grid);
        bound(lo,k);
        bound(k+grid,S);
        ensure(out.used==(S-lo)/grid,"all score cells");
        return out;
    }
};
}
int main(int argc,char**argv){
    using namespace pricing;
    ensure(argc==9,"usage prices <rows> <tariffs> <g in millionths> <ranks> <scores> <inner cells> <pieces> <workers>");
    int g=number(argv[3],722100),ranks=number(argv[4],16384),scores=number(argv[5],65536);
    int nx=number(argv[6],boundX),parts=number(argv[7],boundPieces),workers=number(argv[8],6);
    ensure(ranks==8192&&scores==16384&&nx==(columns==512?288:352),"grid");
    Certificate proof(argv[1],argv[2],g,nx,parts);
    std::cout<<"GRID "<<g<<' '<<ranks<<' '<<scores<<' '<<nx<<' '<<parts<<' '<<workers<<' '<<S<<' '<<clockN<<'\n';
    std::cout<<"crossing "<<proof.dom_j<<" deficit "<<proof.delta<<" available "<<proof.available<<'\n'<<std::flush;
    std::vector<Row> rows(ranks);
    std::vector<std::thread> jobs;
    for(int t=0;t<workers;++t)jobs.emplace_back([&,t]{
        Solver evaluator(proof,S/scores);
        Z hint=Z(3*scores/5)*(S/scores);
        for(int i=t;i<ranks;i+=workers){
            rows[i]=evaluator.run(i*(S/ranks),(i+1)*(S/ranks),hint);
            hint=rows[i].hint;
        }
    });
    for(auto& job:jobs)job.join();
    Prices sums{};
    Z calls=0,units=0;
    for(int i=0;i<ranks;++i){
        auto& row=rows[i];
        std::cout<<i<<' '<<row.calls<<' '<<row.used<<' '<<row.rootwidth;
        calls+=row.calls;
        units+=row.used;
        for(int k=0;k<columns;++k){
            sums[k]+=row.charges[k];
            std::cout<<' '<<row.charges[k];
        }
        std::cout<<'\n';
    }
    Z worst=0;
    for(int i=0;i<columns;++i){
        // One rounding on the combined right side, in scale S.
        Z bill=high(Big(sums[i]),ranks);
        std::cout<<"time "<<i<<' '<<proof.weights[i]<<' '<<sums[i]<<' '<<bill<<'\n';
        worst=max(worst,bill);
    }
    std::cout<<"rectangles "<<calls<<" units "<<units<<'\n';
    std::cout<<"upper "<<worst<<" lower "<<proof.available<<" slack "<<proof.available-worst<<'\n';
    if(proof.lift){
        std::cout<<"height "<<(proof.lft+proof.rgt)*512/S<<' '<<max<Z>(0,worst-proof.available)<<" denominator "
                 <<proof.lift*(proof.rgt-proof.lft)/(S/1024)<<" factor 1024\n";
        return 0;
    }
    if(worst<proof.available){std::cout<<"PASS GRID\n";return 0;}
    std::cout<<"INCONCLUSIVE\n";
    return 2;
}
