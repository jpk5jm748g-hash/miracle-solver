#!/usr/bin/env python3
"""Interval Temple lower enclosure for the real two-centre one-electron Hamiltonian.
H2 lower follows by dropping positive e-e repulsion. No high-precision claim."""
from mpmath import iv
from pathlib import Path
import json
iv.dps=35; I=iv.mpf; R=I('1.4011'); d=I('0.002'); n=6000
D=Path(__file__).resolve().parents[1]/'data'
# J2 = integral g(s) ds; midpoint bounds using exp(+-d) (radial log-Lipschitz).
def primitive(t): return (t/2+I('0.25'))*iv.exp(-2*t)
Jmid=I(0)
for k in range(n):
 s=(I(k)+I('0.5'))*d; a=abs(s-R); b=s+R
 Jmid+=2*(primitive(a)-primitive(b))/(s*R)*d
Jlo=iv.exp(-d)*Jmid; Jhi=iv.exp(d)*Jmid+2*iv.exp(-2*(n*d-R)); J2=I([Jlo.a,Jhi.b]);
S=iv.exp(-R)*(1+R+R**2/3); J=1/R-iv.exp(-2*R)*(1+1/R); K=iv.exp(-R)*(1+R); K2=2*iv.exp(-R)
mu=-I('.5')-(J+K)/(1+S); B=(J2+K2)/(1+S); variance=B-(mu+I('.5'))**2; L=-I('.5')-(J2+K2)/(J+K); H2=2*L+1/R
S2=iv.exp(-2*R)*(1+2*R+(2*R)**2/3); odd=-I('.5')-I('.75')*(1-S2); oddH2=L+odd+1/R
assert mu.b<I('-.5');assert H2.a>I('-2.004');assert oddH2.a>I('-1.61')
result={k:str(v) for k,v in locals().copy().items() if k in ['R','d','J2','S','J','K','K2','mu','variance','L','H2','odd','oddH2']};result.update({'radial_cells':n,'certified_H2_lower_Eh':'-2.004','certified_H2_upper_Eh':'-1.17355','scope':'fixed-nuclei nonrelativistic H2 at R=1.4011; inherited interval upper from V3; no positive certified odd gap'})
(D/'v4_spectral.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
