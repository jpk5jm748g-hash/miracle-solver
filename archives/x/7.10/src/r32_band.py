from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
r=json.loads(Path('results/r31_robust.json').read_text());P0,P1,M0,M1=map(F,r['rectangle'])
alpha=F(3,28); beta=F(1,1000); eps=F(1,10**6)
def root(x,up=False):
 n=10**25; return F(isqrt(x.numerator*n*n//x.denominator)+int(up),n)
l=root(1-beta); h=root(1+beta,True)
def bound(K,Z):
 a=P0/(1+beta)-K-alpha*beta;b=K-alpha*beta-M1/(1-beta)
 c=P1/(1-beta)-K+alpha*beta;d=K+alpha*beta-M0/(1+beta)
 assert min(a,b)>0
 H=max(abs((a*b-(h*Z)**2)/(h*Z*(a+b))),abs((c*d-(l*Z)**2)/(l*Z*(c+d))))
 eta=1/(1+H*H); err=2*alpha*eps/(Z*(1-beta)*(1-eps));assert root(eta)>err;return (root(eta)-err)**2
best=None
for i in range(1600,7280):
 K=F(i,100000)
 a=P0/(1+beta)-K-alpha*beta;b=K-alpha*beta-M1/(1-beta);c=P1/(1-beta)-K+alpha*beta;d=K+alpha*beta-M0/(1+beta)
 if min(a,b)<=0:continue
 Z=root((a*b/(h*(a+b))+c*d/(l*(c+d)))/(h/(a+b)+l/(c+d)))
 score=bound(K,Z)
 if best is None or score>best[0]:best=(score,K,Z)
score,K,Z=best
old=json.loads(Path('results/r31_fixed_impedance.json').read_text());print(float(score),float(K),float(Z),old['passive_band'])
out={'band_lower_exact':str(score),'K':str(K),'Z':str(Z),'band_lower':float(score),'previous':old['passive_band'],'scope':'Finite rational grid of K, exact balancing of lossless rectangle for each K up to outward root rounding; not global lossy optimum.'}
Path('results/r32_band.json').write_text(json.dumps(out,indent=2)+'\n')
