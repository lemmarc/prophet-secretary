
from fractions import Fraction as F
from pathlib import Path
import subprocess,json,tempfile
if not __debug__:raise RuntimeError("enable assertions")
root=Path(__file__).resolve().parents[1]
d=json.loads((root/'certificates/law.json').read_text())
N=50_000_000; H=10**10; D=10**7; Q=10**18; T=10**45
h=list(map(F,d['levels'])); w=list(map(F,d['rates'])); c=F(d['c'])
def exact(x):
 assert x.denominator==1
 return x.numerator
assert len(h)==len(w)==192 and max(h)<6 and max(hi0*Q for hi0 in h)<2**63
assert all(1<x<H for x in h) and h==sorted(h)
assert all(x>=0 for x in w) and c>0 and (sum(w)+c/H)/N<1
hi=[exact(x*Q) for x in h]; wi=[exact(x*D) for x in w]; ci=exact(c*D)
# Signed 128-bit range for all products, given per-loop 5Q assertions.
assert ci*(H*Q)<2**127 and (N+1)*6*Q<2**127 and (sum(wi)+1)*6*Q<2**127
assert 5*Q<2**63 and max(wi+[ci])<2**63 and N*D*H<2**127
assert 6*Q*sum(wi)+ci*Q+2*N*D < Q*N*D
assert 6*Q*sum(wi)+ci*Q+5*Q+2 < 2**127
with tempfile.TemporaryDirectory() as tmp:
 binary=Path(tmp)/'ordinary'
 subprocess.run(['clang++','-O3','-std=c++20','-Wall','-Wextra','-Werror','-pedantic','-fsanitize=undefined','-fno-sanitize-recover=all',str(root/'verification/ordinary.cpp'),'-o',str(binary)],check=True)
 b=int(subprocess.check_output([str(binary)],input=(' '.join(map(str,[N,D,Q,H,ci,len(h)]+hi+wi))).encode()))
def ceil(a,b):return -(-a//b)
def power_upper(p,n):
 # upper bound on (1-p)^n by directed binary powering.
 x=ceil((1-p).numerator*T,(1-p).denominator); y=T
 while n:
  if n&1:y=ceil(y*x,T)
  n//=2
  if n:x=ceil(x*x,T)
 return F(y,T)
P=F(1); prev=F(1); rem=sum(w)
for v,r in zip(h+[F(H)],w+[F(0)]):
 p=(rem+c/H)/N
 P+=(v-prev)*(1-power_upper(p,N));prev=v;rem-=r
assert P>0 and F(b,Q)<F('0.7226354')*P
print('PASS strict upper bound 0.7226354')
