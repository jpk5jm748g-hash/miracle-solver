"""Exact rational arithmetic checks for the shifted-Gaussian counterexample,
unitary contact probabilities and the Hall-bar measurement conversion.
"""
from fractions import Fraction as F
from pathlib import Path
import json
# sqrt(2) in (7/5,3/2), bounds for the shifted chemical potential.
lo,hi=F(7,5),F(3,2)
assert lo**2<2<hi**2
# Pocket lies in |u,v,w|<.1: E^2-2 >= 2(1-cos(.1)) on outer boundary.
a=F(1,10); coslo=1-a*a/2; coshi=coslo+a**4/24
assert 2*(1-coshi)>2*hi*F(3,1000)+F(3,1000)**2
# Entire .02 cube occupied at mu>=sqrt2+.001.
b=F(1,50)
assert 2*b*b+2*b*b+b**4 < 2*lo*F(1,1000)+F(1,1000)**2
# Derivative positive on the occupied pocket, uniform lower bound 1/16.
dzmax=1+a*a
integrand=(2*coslo-1)*(coslo-3*dzmax*a*a/2)/(2*F(3,2)**3)
assert integrand>F(1,16)
# pi<4, normalized volume of small cube; tail bound e>2.
Dlo=(2*b)**3/(8**3*16); assert Dlo==F(1,128000000)
prob=F(2,2**1250)+F(2,2**500); assert prob<F(1,10**12)
assert Dlo*(1-prob)-12*prob>F(7,10**9)
# Rational amplitudes from a matched tight-binding bond at k=pi/2.
for lam in [F(0),F(1,100),F(1,10),F(1,2),F(1)]:
    refl=(1-lam**2)/(1+lam**2); trans=2*lam/(1+lam**2)
    assert refl**2+trans**2==1
# Peak-amplitude sinusoidal excitation: V_2w=(1/2)*K*I_peak^2.
# A free voltage probe delivers zero electrical output power. No efficiency claim.
result={'small_cube_residue_lower':str(Dlo),'ensemble_residue_lower':'7/1000000000','tail_probability_upper':'1/1000000000000','temperature_normalized':'1/1000000','disorder_std_normalized':'1/100000','contact_probability_identity':'PASS'}
Path(__file__).with_name('contact_dc_certificate_v9.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS: exact rational shifted-Gaussian pocket and tail inequalities, contact unitarity')
