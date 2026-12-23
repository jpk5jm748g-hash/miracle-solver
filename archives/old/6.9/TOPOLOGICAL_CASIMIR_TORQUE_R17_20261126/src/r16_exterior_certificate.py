#!/usr/bin/env python3
"""Exact rational exterior angular-cutoff bounds and static electric blocks.
No floating point values enter a proof comparison. Multipole coefficients at
positive Matsubara frequencies are not evaluated by this script.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
pi_lo,pi_hi=F(333,106),F(355,113)
xmax=F(33,1000)
Vprod_lo=(F(2,1000))**2
Vprod_hi=(F(201,100000))**2
VAlo=2*pi_lo**2*F(1,2)*F(3,100)*F(3,200)
VAhi=2*pi_hi**2*F(1,2)*F(3,100)*F(3,200)
VBlo=F(4,3)*pi_lo*F(3,50)**3
VBhi=F(4,3)*pi_hi*F(3,50)**3
assert Vprod_lo<VAlo*VBlo and Vprod_hi>VAhi*VBhi
s3=F(7,4); assert s3*s3>3
kaplo=2*pi_lo*F(1380649,10**29)*300/(F(1055,10**37)*299792458*10**6)
assert kaplo>F(4,5)
# enclosing spheres of radii 0.8 and 0.4; real radii 0.53 and 0.06
assert F(53,100)/F(4,5)<F(2,3)
assert F(3,50)/F(2,5)==F(3,20)
gs=F(4,5); g=F(141,100)
q=F(3,4)
assert 1+F(8,25)+F(8,25)**2/2>1/q  # exp(kappa_1*gs/2)>4/3
# ||K||_F <= sqrt(3)*8 exp(-kappa r/2)/r^3
C=F(201,100000)*s3*8/(4*pi_lo*g**3)
Cs=F(201,100000)*s3*8/(4*pi_lo*gs**3)
def sqrt_upper(z):
    scale=10**80
    return F(isqrt((z.numerator*scale**2)//z.denominator)+1,scale)
def S(t,j):
    b=t*t
    return b**j*((2*j+1)/(1-b)+2*b/(1-b)**2)
def E(j):
    ta,tb=F(2,3),F(3,20)
    return Cs*(sqrt_upper(S(ta,j)*S(tb,0))+sqrt_upper(S(ta,0)*S(tb,j)))
# Both truncated and actual Z norm <= qstar; use contrast maximum and J>=1.
qstar=F(1,100)
assert xmax**2*(C+E(1))**2<qstar
# trace derivative error: E_Z <= xy e(c+chat), E_Z' <= (2+2aB)E_Z
# second resolvent term: E_Z * xy*(2+2aB)*chat^2/(1-qstar)^2
# since xy*chat^2 <= qstar, combine into (2+2aB)*E_Z/(1-qstar)^2.
# thermal sum w0=1/2, sum_{n>=1} q^(2n) = q^2/(1-q^2).
normal=64*pi_hi**2*2**6/Vprod_lo
thermal=F(1,2)+q*q/(1-q*q)
def bound(j):
    e=E(j)
    return normal*(2+2*xmax)*e*(2*C+e)*thermal/(1-qstar)**2
rows=[]
for j in [10,20,30,40,50,60,70,80,90,100]:
    b=bound(j); rows.append({'J':j,'bound':float(b),'exact_bound':str(b),'translation_error_factor':float(E(j))})
    print('J',j,'normalized torque cutoff upper',float(b))
for tol in [F(1,100), F(1,10**4), F(1,10**6), F(1,10**8)]:
    j=next(j for j in range(1,200) if bound(j)<tol)
    print('target',float(tol),'first passing J in this bound',j,float(bound(j)))
# exact normalized dipole and quadrupole for spherical probe
x=F(1,50)
D=x/(1+x/3)
Qperp=x/(5*(1+x/5)); Qpar=x/(5*(1+3*x/5))
assert D==F(3,151) and Qperp==F(1,251) and Qpar==F(1,253)
# A dipole entry, midpoint and operator contraction error; M_yy=1/4,M_zz=1/2,M_yz=1/4
mid=(x+x/(1+x))/2
rad=(x-x/(1+x))/2
M_yz=F(1,4); dyz=rad*sqrt_upper(F(1,8))
lo,hi=mid*M_yz-dyz,mid*M_yz+dyz
assert lo>F(48,10000) and hi<F(51,10000)
print('A dipole yz / V_A interval',float(lo),float(hi))
print('B normalized dipole',D,'quad perp',Qperp,'quad parallel',Qpar)
result={'scope':'Exact-arithmetic angular translation truncation for isolated two-body determinant with exact compressed single-body responses. No positive-frequency exterior coefficients solved. Static electric blocks in explicit incident-field normalization.', 'input_contrast_ceiling':str(xmax),'temperature_K':300,'J_rows':rows,'cutoff_targets':{str(t):next(j for j in range(1,200) if bound(j)<t) for t in [F(1,100),F(1,10**4),F(1,10**6),F(1,10**8)]},'A_dipole_yz_over_VA':[float(lo),float(hi)],'A_dipole_yz_exact':[str(lo),str(hi)],'B_dipole_over_VB':str(D),'B_quadrupole_perp_over_VB':str(Qperp),'B_quadrupole_parallel_over_VB':str(Qpar),'B_basis':['D1=diag(1,-1,0)','D2=diag(1,1,-2)','xy','xz','yz'],'B_Q_over_VB':[[str(v) for v in row] for row in [[Qpar,-Qpar,0,0,0],[-Qpar,Qpar,0,0,0],[0,0,Qperp,0,0],[0,0,0,0,0],[0,0,0,0,Qperp]]]}
(ROOT/'results/r16_exterior_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
print('R16 exact fraction certificate PASS')
