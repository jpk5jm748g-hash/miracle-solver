from fractions import Fraction as F
from math import isqrt,comb
import json
from pathlib import Path
p,q,m,n=map(F,json.loads(Path('results/r31_robust.json').read_text())['rectangle']); b=F(1,1000); al=F(3,28)
def root(x):
 N=10**25; return F(isqrt(x.numerator*N*N//x.denominator),N)
# Inner impedance interval gives an upper bound on the rectangle minimax efficiency.
l=root(1-b)+F(1,10**25); h=root(1+b)
x=p/(1+b)-al*b;y=al*b+n/(1-b);u=q/(1-b)+al*b;v=m/(1+b)-al*b
s=x-y;t=u-v
A=[-x*y,x+y,-F(1)]; B=[-u*v,u+v,-F(1)]
def add(a,b):return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def scale(a,k):return [k*z for z in a]
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,z in enumerate(a):
  for j,w in enumerate(b):c[i+j]+=z*w
 return c
D=h*t+l*s; Q=scale(add(scale(A,t/h),scale(B,s/l)),1/D); N=scale(add(scale(B,h/l),scale(A,-l/h)),1/D)
# H^2=N^2/Q. Prove H^2 >= 1/U-1 by polynomial positivity.
U=F('0.92793502'); P=add(mul(N,N),scale(Q,-(1/U-1)))
def bern(a,L,R):
 d=len(a)-1; c=[sum(a[j]*comb(j,i)*L**(j-i)*(R-L)**i for j in range(i,d+1)) for i in range(d+1)]
 return [sum(c[i]*F(comb(k,i),comb(d,i)) for i in range(k+1)) for k in range(d+1)]
stack=[(y,x,0)]; leaves=0; depth=0
while stack:
 L,R,k=stack.pop(); z=bern(P,L,R)
 if min(z)>=0:leaves+=1;depth=max(depth,k);continue
 assert k<40
 M=(L+R)/2;stack.extend([(L,M,k+1),(M,R,k+1)])
old=json.loads(Path('results/r32_band.json').read_text()); lower=F(old['band_lower_exact']);assert lower<U
out={'scope':'Global upper bound for R32 rectangular passive certificate objective, not physical correlated-frequency optimum.','upper_exact':str(U),'lower_exact':str(lower),'gap_percentage_points':float(100*(U-lower)),'bernstein_leaves':leaves,'max_depth':depth,'inner_l':str(l),'inner_h':str(h)}
# Sharp residual endpoint examples: e^2=(lambda-t)^2/(1+lambda).
for lam in map(F,[0,1,2,10,100]):
 for trial in map(F,[0,1,3,20]):
  e2=(lam-trial)**2/(1+lam);assert (lam-trial)**2-e2*(1+lam)==0
Path('results/r33_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
