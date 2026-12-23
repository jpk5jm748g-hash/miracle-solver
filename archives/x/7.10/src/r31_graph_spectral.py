"""Exact spectral lower certificate using the R25 local rigid estimates and a twisted graph.
No continuum eigenvalue is inferred from a floating point eigensolver.
"""
from fractions import Fraction as F
from math import isqrt, factorial
from pathlib import Path
import json
N=23; CP=30960; CF=29520; D=F(205,1587)
A0=4*CP*331*151; A1=A0+4000*CF
pl=F('3.141592653589793238462643383279');ph=F('3.141592653589793238462643383280')
assert 48*ph<151 and 48*pl>150
# D_i volume V/23, mean |x|^2=17/4, min rigid moment 69/32.
assert D==(1+F(17,4)/F(69,32))/23
# Verify exact lower bound for pi via alternating arctangent series.
def atan(x,n):
 s=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n)),F(0));t=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
a,b=atan(F(1,5),32);c,d=atan(F(1,239),12);assert pl<16*a-4*d<16*b-4*c<ph
# D_i angular assignment [(i-1)*2*pi/N,i*2*pi/N] lies in R25 sector P_i.
assert all(F(i-1,12)<=F(2*(i-1),N) and F(2*i,N)<=F(i+1,12) for i in range(1,N+1))
def sqrtup(x,n=10**40):return F(isqrt(x.numerator*n*n//x.denominator)+1,n)
def graph_mu_lower(k):
 # k=angular numerator; 0<=k<=23, x=k*pi/(2*23)<=pi/2.
 # alternating Taylor through -x^7/7! is a lower bound. Evaluate each signed term outward.
 a=F(k,2*N)*pl;b=F(k,2*N)*ph
 s=a-b**3/6+a**5/120-b**7/5040
 assert s>0
 return 4*s*s
def enclosure(A,k):
 return 1/(sqrtup(D*A/graph_mu_lower(k))+sqrtup(F(CP)))**2
def free_lower(j):
 if j<7:return F(0)
 if j>=139:return F(1,CP)
 return enclosure(A0,(j-1)//6)
def twisted_lower(j,kappa=None):
 if j>=139:return F(1,CP)
 assert j>=1
 # antiperiodic N-cycle spectrum, each scalar repeated by six rigid coordinates.
 k=2*((j-1)//12)+1
 A=F(A1) if kappa is None else max(F(A1),4000/kappa)
 return enclosure(A,k)
base=json.loads(Path('results/r30_hard_ritz.json').read_text())
rows=[];improved=0
for row in base['intervals']:
 k=F(row['kappa']);ls=list(map(F,row['lower_exact']));us=list(map(F,row['upper_exact']));new=[max(l,free_lower(j),twisted_lower(j,k)) for j,l in enumerate(ls,1)];assert all(0<l<=u for l,u in zip(new,us));improved+=sum(a>b for a,b in zip(new,ls));rows.append({'kappa':str(k),'lower_exact':list(map(str,new)),'upper_exact':list(map(str,us)),'lower':list(map(float,new)),'upper':list(map(float,us))})
hard=[twisted_lower(j) for j in range(1,9)];tau=free_lower(7);t_old=F(1,68086179360);g_old=F(1,68154295059360)
assert tau>t_old and hard[0]>g_old
out={'scope':__doc__,'N':N,'patch_CP':CP,'face_CF':CF,'assigned_mass_factor':str(D),'graph_energy_A_free':A0,'graph_energy_A_twisted':A1,'free_seventh_lower_exact':str(tau),'free_seventh_lower':float(tau),'hard_first_lower_exact':str(hard[0]),'hard_first_lower':float(hard[0]),'free_improvement':float(tau/t_old),'hard_improvement':float(hard[0]/g_old),'improved_endpoints':improved,'rows':rows}
Path('results/r31_graph_spectral.json').write_text(json.dumps(out,indent=2)+'\n')
print({k:v for k,v in out.items() if k not in ('scope','rows','free_seventh_lower_exact','hard_first_lower_exact')})
