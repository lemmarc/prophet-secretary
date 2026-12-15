"""Exact shape and moment certificates for the coalesced incremental charge."""
import sys
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256

rows = Path(sys.argv[1])
D = Q(261,100)
l0 = Q(61,100)
j0 = Q(37,20)
g = Q(7221,10000)
assertion = 'coalesced charge'


def need(b,msg):
    if not b:
        raise ValueError(msg)


def up(a,b):
    return (a+b-1)//b


def fbound(k,upper=False):
    """Bound f(k)=sum k^m/(m+1)! with an optional geometric tail."""
    v = Q(1)
    for i in range(15,1,-1):
        v = 1+k*v/i
    if upper:
        v += Q(2)*k**15/20922789888000   # 16! and k/17 < 1/2
    return v


def moments():
    n=8192
    end=9225
    need(fbound(Q(end,n))>j0,'k range')
    lower=None
    prev=Q(1)
    counts=[0,0,0]
    for i in range(end):
        a=prev
        prev=fbound(Q(i+1,n))
        b=prev+2*Q(i+1,n)**15/20922789888000
        r=a*(1+Q(i,2*n)*a)
        M=(b**3/2-(r-b*b)/D)/r
        c0=a-M
        c1=2*a*a-M*(1+2*r+b*(b-1)/l0)
        c2=a**3-M*(2*r-a*(a-1)/(l0*D))
        need(c0>0 and M>0 and 2*r-a*(a-1)/(l0*D)>0,'constant or coefficient sign')
        if c2<0:
            margin=min(c0,c0+D*c1+D*D*c2)
            counts[0]+=1
        elif c1<0:
            need(c2>0,'quadratic sign')
            margin=c0-c1*c1/(4*c2)
            counts[1]+=1
        else:
            margin=c0
            counts[2]+=1
        need(margin>0,f'polynomial comparison {i}')
        lower=margin if lower is None else min(lower,margin)
    print('exponential-moment grid',end,'steps of',Q(1,n),'cases',counts,
          'margin >=',Q(int(10**6*lower),10**6))


def exp_lower(t):
    """For t a signed integer, floor lower bound on exp(t/16384) times P."""
    v=2**60+t*(2**60//(16384*65536))
    need(v>0,'positive exponential factor')
    for _ in range(16):
        v=v*v//2**60
    return v*P//2**60


P=2**36


def shape():
    raw=rows.read_bytes()
    digest=sha256(raw).hexdigest()
    print('row SHA256',digest)
    heights=[10**7]+[0]*160
    for i,line in enumerate(raw.splitlines()[:159]):
        j,_,_,height=map(int,line.split())
        need(j==159-i and heights[j+1]<=height<=10**7,'row order')
        heights[j]=height

    def upperG(x):
        need(0<=x<P,'row interpolation range')
        j,r=divmod(160*x,P)
        top=(P-r)*heights[j]+r*heights[j+1]
        return up(7221*P*P*10**7,10000*P*10**7-7221*top)

    expneg=[exp_lower(-i) for i in range(3*16384+1)]
    n=512
    blocks=329  # K up to 329/256 > log(10000/2779)
    need(2779*exp_lower(64*blocks)>10000*P,'K range')
    lowest,highest=P,0
    for i in range(blocks):
        lam=min(P,2779*exp_lower(64*i)//10000)
        b=[expneg[up(64*(i+1)*(n-k),n)] for k in range(n)]
        for _ in range(5):
            prefix=0
            d=[]
            for x in b:
                d.append(upperG(lam*prefix//(n*P)))
                prefix+=x
            total=0
            for k in reversed(range(n)):
                total+=d[k]
                x=up(16384*total,n*P)
                need(x<len(expneg),'exponential table range')
                b[k]=max(b[k],expneg[x])
        lo=sum(b)//n
        hi=up(sum(up(P*P,x) for x in b),n)
        lowest=min(lowest,lo)
        highest=max(highest,hi)
    print('shape blocks',blocks,'of',Q(1,256),'clock cells',n,'iterations',5)
    print('ell >=',Q(lowest,P),'j <=',Q(highest,P))
    need(Q(lowest,P)>=l0 and Q(highest,P)<=j0,'shape moments')


if __name__=='__main__':
    print('coefficient',g,D)
    need(g/(1-g)<D and g*(1-g)>Q(1,5),'floor and pair')
    shape()
    moments()
    print('PASS',assertion)
