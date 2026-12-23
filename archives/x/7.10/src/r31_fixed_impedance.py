"""Exact acceptance of a band design retaining the R30 radiation impedance.
The chosen K=329/10000 is a feasible grid candidate, not a global band optimum."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
n=10**35
def sq(x,up=False):return F(isqrt(x.numerator*n*n//x.denominator)+int(up),n)
r=json.loads(Path('results/r31_robust.json').read_text());old=json.loads(Path('results/r30_robust_local_stress.json').read_text());P0,P1,M0,M1=map(F,r['rectangle']);Z=F(old['Z_rounded']);K=F(329,10000);alpha=F(3,28);beta=F(1,1000);eps=F(1,10**6);pl=F('3.141592653589793238462643383279');ph=F('3.141592653589793238462643383280')
def eta(a,b,z):return z*z*(a+b)**2/((a*a+z*z)*(b*b+z*z))
am=P0/(1+beta)-K-alpha*beta;ap=P1/(1-beta)-K+alpha*beta;bm=K-alpha*beta-M1/(1-beta);bp=K+alpha*beta-M0/(1+beta);assert min(am,bm)>0
lossless=min(eta(am,bm,Z*sq(1+beta,True)),eta(ap,bp,Z*sq(1-beta)));err=2*alpha*eps/(Z*(1-beta)*(1-eps));assert sq(lossless)>err
loss=(sq(lossless)-err)**2
wlo=10**5*sq(2*alpha/ph**2);whi=10**5*sq(2*alpha/pl**2,True);power=loss*10**7*Z/whi*wlo*wlo*(1-beta)*F(1,10**12)/2
assert loss>F(old['band_passive_exact']) and power>F(old['power_W_lower_exact'])
center=min(eta(P0-K,K-M1,Z),eta(P1-K,K-M0,Z));out={'scope':__doc__,'K_rounded':str(K),'Z_rounded':str(Z),'center_exact':str(center),'center':float(center),'lossless_band_exact':str(lossless),'lossless_band':float(lossless),'passive_band_exact':str(loss),'passive_band':float(loss),'power_W_lower_exact':str(power),'power_W_lower':float(power)}
Path('results/r31_fixed_impedance.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if 'exact' not in k})
