"""Exact rational enclosure of one mixed-channel achievable rate and converse."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
# Log series on [1,2], with positive omitted terms bounded by geometric tail.
def lnbase(x):
 w=(x-1)/(x+1); n=32; lo=2*sum((w**(2*j+1)/ (2*j+1) for j in range(n)),F(0)); hi=lo+2*w**(2*n+1)/((2*n+1)*(1-w*w)); return lo,hi
LN2=lnbase(F(2))
def lg(x):
 if x<=0:raise ValueError(x)
 m=0
 while x<1:x*=2;m-=1
 while x>2:x/=2;m+=1
 l,u=lnbase(x);return F(m)+l/LN2[1],F(m)+u/LN2[0]
def hr(x):
 if x in (0,1):return F(0),F(0)
 l,u=lg(x);k,v=lg(1-x);return -x*u-(1-x)*v,-x*l-(1-x)*k
def hs(l,u):
 # monotonicity of entropy across the midpoint, plus endpoint bounds
 hl=hr(l);hu=hr(u);return min(hl[0],hu[0]),F(1) if l<=F(1,2)<=u else max(hl[1],hu[1])
def sqrt_bounds(x):
 n=10**24;k=isqrt((x.numerator*n*n)//x.denominator);return F(k,n),F(k+1,n)
p=z=F(4,5)
def ext(u):
 q=1-u+p*u; l,v=sqrt_bounds(1-4*(1-u)*p*u*(1-z*z)/q**2); el,eu=hs((1+l)/2,(1+v)/2);hl,hu=hr(p*u/q);return q*(hl-eu),q*(hu-el)
def lower(u):
 l,v=ext(u); b=1-u+u*(1-p); a,c=hr(u*(1-p)/b);return l-b*c,v-b*a
x=[F(i,1000) for i in [513,514,515,516]]; y=[ext(i) for i in x]
# concavity gives f(t)<=f(.514) outside to left (positive next slope), and f(t)<=f(.516) outside to right (negative previous slope).
assert y[2][0]>y[1][1] and y[2][0]>y[3][1]
slope=(y[1][1]-y[0][0])/(x[1]-x[0]); hi=max(y[1][1],y[3][1],y[1][1]+max(F(0),slope)*(x[3]-x[1])); lo=lower(F(278,1000))[0]
assert lo>F(11039,100000) and hi<F(4742,10000)
# Exact decimal enclosure, not optimized numerical estimate.
res={'p':'4/5','z':'4/5','input_population':'139/500','certified_capacity_lower':'0.11039','certified_capacity_upper':'0.4742','computed_lower_approx':float(lo),'computed_upper_approx':float(hi),'checks':4,'method':'rational log/sqrt bounds, concavity of degradable extension'}
(Path(__file__).resolve().parents[1]/'results'/'r28_rational_bounds.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
