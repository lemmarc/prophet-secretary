// A floating proposal may accelerate an inverse, never decide an inequality.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using std::min;
using std::max;
using I=std::int64_t;
using W=__int128;
constexpr I S=10000000;
static void check(bool x){if(!x) std::abort();}
static I down(W a,W b) {
    check(b>0);
    W q=a/b-(a%b<0);
    check(q>-(W(1)<<62) && q<(W(1)<<62));
    return I(q);
}
static I up(W a,W b) {return -down(-a,b);}
struct Arc {
    I r,l,k,b,c,intercept,slope;
    // Is the lower trial X/S below the inverse at T/S?
    bool lower(I X,I T) const {
        if(X<=S) {
            I h=S-X;
            I d=r*S+l*h;
            I num=d-k*h;
            return W(num)*(b*X+c*S)<=W(d)*T*S;
        }
        // Continue Q linearly with derivative b+(b+c)k/r at 1.
        return W(X-S)*(b*r+(b+c)*k)<=W(T-b-c)*S*r;
    }
    I cost(I T) const {
        // Solve the quadratic after clearing the positive affine denominator.
        double f=double(b),p=double(c),v=double(k),w=double(l);
        double x;
        if(T>=b+c) x=1+double(T-b-c)/(f+(f+p)*v/r);
        else{
            double h=double(r+l);
            double m=(h-v)*f+(v-w)*p+double(T)*w;
            double a=f*(v-w),d=h*T-(h-v)*p;
            x=2*d/(m+std::sqrt(std::max(0.,m*m+4*a*d)));
        }
        I X=(x>0 && x<=256)?I(x*S): (x>256 ? 256*S:0);
        if(!lower(X,T)){
            if(X>0 && lower(X-1,T)) --X;
            else {
                I lo=0,hi=X;
                while(lo+1<hi){I mid=(lo+hi)/2;if(lower(mid,T))lo=mid;else hi=mid;}
                X=lo;
            }
        }
        check(X>=0 && X<=256*S && lower(X,T));
        return max<I>(0,intercept-slope*X/S);
    }
};
static Arc arc(I n,I i,I z,I g,I a,I tangent,I q,I overlap) {
    I v=i*S/n, w=((i+1)*S+n-1)/n;
    I k=g*v/S, G=S-g*a/S;
    // X <= min(1, positive root of X(1-k+kX/2)=z).
    I left=0,right=S+1;
    while(left+1<right){
        I x=(left+right)/2;
        if(W(x)*(2*S*S-k*(2*S-x))<=2*W(z)*S*S)left=x;
        else right=x;
    }
    I x=left;
    I y=max<I>(0,min({a-up(W(w)*(S-x),S),S-w,S-z}));
    I ytop=up(max<W>(0,W(S-a)*S-W(v)*x),z);
    I R0=S-k/2;
    R0=min(R0,up(W(S+2*G-k)*(S+2*G-k),8*G));
    check(0<R0 && R0<=S);
    I U=max<I>(0,S-z*S/R0);
    // Choose any overlap coefficient in [0,1], then check the rational bound.
    I min_slope=U*ytop>0?min<I>(S,down(W(y)*S*S,W(U)*ytop)):(y>0?S:0);
    I cap=max(min_slope,overlap*min(S,2*v)/S);
    check(0<=cap && cap<=S);
    auto r_of=[&](I f) {
        return S-down(W(g)*f*a,S*S)+up(W(g)*f*f*U*(S-a-v),W(2)*z*S*S*S);
    };
    if(r_of(cap)<S/20) {
        I lo=0,hi=cap;
        while(lo+1<hi){I f=(lo+hi)/2;if(r_of(f)>=S/20)lo=f;else hi=f;}
        cap=lo;
    }
    const I r=r_of(cap);
    const I l=up(W(g)*v*cap,S*S)+up(W(g)*cap*cap*U*v,W(2)*z*S*S*S);
    check(r>=S/20 && l>=0 && r+l<=200*S && k<r+l);
    I beta=g*z/(3*(S-z));
    I R=G-beta*y/S, D=0;
    if(a>w*(S-x)/S-S/20){
        beta=min(beta,3*S/5);
        R=G-down(W(beta)*(a-w),S);
        D=beta*w/S;
    }
    check(0<R && R<=2*S && D>=0 && D<=S);
    auto linear=[&](I t){return S-k*t/S-down(W(k)*t*t*D,2*W(S)*S*S);};
    auto constant=[&](I t){return up(W(k)*t*t*R,2*W(S)*S*S);};
    auto ok=[&](I t){return linear(t)>0 && constant(t)<=2*S
                              && W(r+l-k)*constant(t)<W(z)*(r+l);};
    I t=tangent;
    if(!ok(t)){
        I lo=0,hi=t;
        while(lo+1<hi){I h=(lo+hi)/2;if(ok(h))lo=h;else hi=h;}
        t=lo;
    }
    check(ok(t));
    const I b=linear(t),c=constant(t);
    return {r,l,k,b,c,S+(q*c+S-1)/S,S-(q*b+S-1)/S};
}
