"""Closes one localized conditional step. Caller supplies verified parent and log.
Usage: python certify.py parent.rows price.in prices.grid [new.rows].
No new row file is created for a terminal (no tilt) test.
"""
from pathlib import Path
import sys,math,hashlib
from fractions import Fraction as F
from itertools import accumulate
def ceil(a,b):
    return -(-a//b)
def require(ok):
    if not ok:raise ValueError("uncertified")
def data(p):
    path=Path(p)
    print(p,hashlib.sha256(path.read_bytes()).hexdigest())
    return path.read_text().splitlines()
if not __debug__:raise RuntimeError('enable assertions')
N=131072
ceiling=ceil
Fr=F
def moment(u,S):
    # Independent upper, on every clock step, for t U(t x) with t in [0,1].
    # For t x in a prior cell j the area there cannot exceed (j+1)*U_j/N.
    run=0;bound=[]
    for i,y in enumerate(u):
        bound.append(max(y,ceiling(run,max(1,i))))
        run=max(run,y*(i+1))
    bound=list(reversed(list(accumulate(reversed(bound),max))))
    integ=list(accumulate(bound[:-1],initial=0))
    # P(a/b)=int_0^{a/b}bound in exact units b*N*S.
    def P(a,b):
        i,r=divmod(a*N,b)
        return b*integ[i]+r*bound[i]
    # 16384 sample cells. True 3/5 is not floor(3S/5)/S.
    M=16384
    precision=1<<46
    def test(num,den):
        b=den*M
        total=P(M*num,b)
        c=b*N*S
        assert total*5<c*4
        sums=0;lo=0;sq=0
        for j in range(M+1):
            d=c-total+P(j*num,b)
            if j<M:
                r=ceiling(c*precision,d)
                sums+=r
                sq+=r*r
            if j:lo+=c*precision//d
        return (Fr(num*lo,den*M*precision),Fr(num*sums,den*M*precision),
                Fr(num*sq,den*M*precision**2), Fr(c-total,c))
    _,left,_,_=test(3,5)
    right,_,j,den=test(S*635//1000,S)
    assert left<1<right and j<Fr(19,10) and den>Fr(1,5)
    return math.ceil(j*S)

def main(argv):
    parent,price,log=argv[:3]
    lines=[list(map(int,t.split())) for t in data(parent)]
    require(len(lines)==159 and [v[0] for v in lines]==list(range(159,0,-1)))
    H=[10**7]+[v[3] for v in reversed(lines)]+[0]
    require(all(x>=y for x,y in zip(H,H[1:])))
    l,r,lift,k,threshold,m,*proposals=map(int," ".join(data(price)).split())
    J=len(proposals)
    require(J in [512,1024] and 0<l<r<1024 and lift>=0)
    record=data(log)
    require(record[0].split()[0]=='GRID')
    g,n,M,x,parts,workers,S,N=map(int,record[0].split()[1:])
    require(g==722100 and n==8192 and parts==1 and x==(288 if J==512 else 352) and S==2**25 and N==131072 and M==2*n)
    require(0<=m<=J//4 and 0<=k<=S//8 and 0<=threshold<=S)
    cap,delta,av=map(int,record[1].split()[1::2])
    require(10*cap<=19*S)
    values=[]
    total=avail=pref=prefix0=0
    previous=9*S
    maxW=[0]*J
    minW=3*S
    for i in range(N):
        z,y=divmod(i*160,N)
        h=(N-y)*H[z]+y*H[z+1]
        U=ceil(S*g*N*10**7,10**6*N*10**7-g*h)
        values.append(U)
        t=i*J//N
        proposal=proposals[t]-(4*i if t==0 else 0)
        previous=min(previous,proposal*U//(2*S))
        hi=ceil(S*previous,U);lo=S*previous//U
        minW=min(minW,lo)
        maxW[t]=max(maxW[t],hi)
        extra=lift if l*N<=i*1024<r*N else 0
        require(previous>=0 and hi<=3*S)
        require(pref>=i*i*hi and prefix0>=i*i*(previous+extra))
        pref+=(2*i+1)*lo
        prefix0+=(2*i+1)*(previous+extra)
        avail+=previous*(h*S//(N*10**7))
        total+=U
    values.append(ceil(S*g,10**6))
    require(moment(values,S)<=cap)
    require(avail//(N*S)==av and ceil(total,N)-S==delta)
    # minW*g is a separate positive lower bound, with no tilt.
    require(minW*(g*S//10**6)//S>=12*k)
    # Common column zero can absorb all unused budget, including at the first eligible triangle.
    require(m==0 or F(maxW[0],S)*(F(10**6,g)-1)>F(5,8)*F(J,m*(m+1)))
    require(F(9,10)/(2*F(g,10**6))<F(5,8))
    sums=[0]*J
    visits=0
    for i,line in enumerate(record[2:2+n]):
        idx,calls,amt,root,*v=map(int,line.split())
        require(idx==i and calls>0 and amt==M-2*i and root>=0 and len(v)==J and min(v)>=0 and max(v)<100*S)
        visits+=calls
        sums=[a+b for a,b in zip(sums,v)]
    bills=[ceil(v,n) for v in sums]
    upper=max(bills)
    for j,line in enumerate(record[2+n:2+n+J]):
        require(line==f'time {j} {maxW[j]} {sums[j]} {bills[j]}')
    tail=record[2+n+J:]
    require(tail[:2]==[f'rectangles {visits} units {n*(n+1)}',f'upper {upper} lower {av} slack {av-upper}'])
    print('g',g,'R',n,'W',M,'J',J,'visits',visits,'units',n*(n+1),'moment',cap,'delta',delta)
    print('W min',minW,'first max',maxW[0],'max column',bills.index(upper),'available',av,'upper',upper,'slack',av-upper)
    if lift==0:
        require(len(argv)==3 and tail[2:]==(['PASS GRID'] if upper<av else ['INCONCLUSIVE']))
        require(upper<av)
        print('STRICT')
        return
    require(len(argv)==4 and upper>=av)
    require(tail[2:]==[f'height {(l+r)//2} {upper-av} denominator {lift*(r-l)} factor 1024'])
    x=F(l+r,2048)
    value=F(1024*(upper-av),lift*(r-l))
    print('H at',x,'<=',value)
    # Every retained height is a convex secant or an old upper. All pairs exhaustively compared.
    v=[F(a,10**7) for a in H]
    t=x*160
    require(t.denominator==1)
    j=int(t)
    v[j]=min(v[j],value)
    out=[]
    for i in range(161):
        a=min([v[i]]+[((b-i)*v[c]+(i-c)*v[b])/(b-c) for c in range(i) for b in range(i+1,161)])
        out.append(math.ceil(a*10**7))
    require(all(a>=b for a,b in zip(out,out[1:])) and out[0]==10**7 and out[-1]==0)
    with Path(argv[3]).open('x') as f:
        for i in range(159,0,-1):
            print(i,H[i],0,out[i],out[i],file=f)
    print('new heights',sum(a<b for a,b in zip(out,H)),hashlib.sha256(Path(argv[3]).read_bytes()).hexdigest())
if __name__=='__main__':main(sys.argv[1:])
