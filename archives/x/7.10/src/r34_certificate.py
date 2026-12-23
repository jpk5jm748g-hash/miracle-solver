from fractions import Fraction as F
from math import isqrt,ceil
from pathlib import Path
import json
p,q,m,n=map(F,json.loads(Path('results/r31_robust.json').read_text())['rectangle'])
s0,s1=(p+m)/2,(q+n)/2
g0,g1=(p-n)/2,(q-m)/2
step=F(1,100000); e=step/2
# grid includes endpoints by outward extension
K0,K1=s0//step,ceil(s1/step); Z0,Z1=g0//step,ceil(g1/step)
# at nearest settings a=gamma-dK, b=gamma+dK, Z=gamma+dZ
H=(2*g0*e+2*e*e)/(2*g0*(g0-e)) # decreasing bound in gamma
eta=1/(1+H*H)
assert eta>F('0.99999996')
# Band: relative form order, terminal mass detuning, radiation variation.
alpha=F(3,28); beta=F(1,1000); eps=F(1,1000000)
# |a-gamma|, |b-gamma| <= D, |Z(w)-gamma| <= R
D=e+alpha*beta/(1-beta)+alpha*beta
R=e+(g1+e)*beta # |sqrt(t)-1| <= beta
# |ab-Z^2| <= 2 gamma(D+R)+D^2+R^2
# denominator >= 2(gamma-R)(gamma-D), decreasing bound with gamma
Hb=(2*g0*(D+R)+D*D+R*R)/(2*(g0-R)*(g0-D))
eta_b=1/(1+Hb*Hb)
def sqrtlo(x):
 N=10**25;return F(isqrt(x.numerator*N*N//x.denominator),N)
err=2*alpha*eps/((g0-e)*(1-beta)*(1-eps))
assert sqrtlo(eta_b)>err
loss=(sqrtlo(eta_b)-err)**2
out={'scope':'Existence of a nearest grid setting for each exact compliance pair; no selection/calibration or physical actuator certified. Band uses inherited relative passive loss hypothesis.','K_index_range':[K0,K1],'Z_index_range':[Z0,Z1],'settings':(K1-K0+1)*(Z1-Z0+1),'step':str(step),'gamma_min':str(g0),'center_lower_exact':str(eta),'center_lower':float(eta),'band_lossless_lower':float(eta_b),'band_passive_lower_exact':str(loss),'band_passive_lower':float(loss)}
Path('results/r34_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
