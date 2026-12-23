#!/usr/bin/env python3
"""Exact finite CAR spectrum and rational examples of analytic R13 bounds.
Proofs of the infinite-dimensional and thermodynamic statements are in the manuscript.
The spectral examples are mathematical test spectra, not material data.
"""
from pathlib import Path
from fractions import Fraction as F
import sympy as s
import math,json
O=Path('results'); u,t,x=s.symbols('u t x',real=True)
def ann(j):
    a=s.zeros(16)
    for k in range(16):
        if (k>>j)&1:a[k^(1<<j),k]=(-1)**((k&((1<<j)-1)).bit_count())
    return a
c=[ann(j) for j in range(4)]; I=s.eye(16); n=[a.T*a for a in c]
Q=(n[0]+n[1]-I)**2+(n[2]+n[3]-I)**2
T=-t*(c[0].T*c[2]+c[2].T*c[0]+c[1].T*c[3]+c[3].T*c[1]);H=u*Q/2+T
polys=[(x-u),((x-u/2)**2-t*t)**2,x**3*(x-u)*(x*x-u*x-4*t*t),((x-u/2)**2-t*t)**2,(x-u)]
for N in range(5):
    idx=[k for k in range(16) if k.bit_count()==N]; block=H.extract(idx,idx);p=block.charpoly(x);assert s.expand(p.as_expr().subs(p.gen,x)-polys[N])==0
# U=12, Omega=1, g=.01; use outward rational r interval from Taylor.
U=F(12);g=F(1,100);om=F(1);u=U-2*g*g/om; a=(g/om)**2;rlo=1-a;rhi=1-a+a*a/2
# outward square-root bounds with integer arithmetic
S=10**12
def sqlo(z):return F(math.isqrt(z.numerator*S*S//z.denominator),S)
def squp(z):return sqlo(z)+F(1,S)
lo=sqlo(u*u+16*rlo*rlo)-2;hi=squp(u*u+16)-2*rlo
assert lo>F('10.648') and hi<F('10.650')
# Young form comparison at epsilon=.5: isolated grand canonical dimer ground.
up=U-4*g*g/om
# lower electronic energy >-.5, next energy exactly zero, so second full eigenvalue >=0.
assert up>F('11.99') and up*up+16<(up+1)**2
assert up/2-1>0 and up>0
fullgap=(sqlo(U*U+16)-U)/2
assert fullgap>F('.3245')
# finite connected system: |Delta shift| <=4*V*sqrt(5)*tprime
Vs=[64,216,512]; radii=[lo/(4*v*squp(F(5))) for v in Vs]
# exact two-resolution kernel bounds. Max = 1/(3 eta) at nu^2=2 eta^2.
a,b=s.symbols('a b',positive=True)
assert s.factor((a+b)*(a+4*b)-9*a*b)==(a-2*b)**2
# Three-resolution kernel; check simple universal envelope and tail.
rr=[F(1),F(2),F(4)]; bb=[-r/math.prod(q*q-r*r for q in rr if q!=r) for r in rr]; C=1/sum(bb); coeff=[C*z for z in bb]
assert sum(coeff)==1 and sum(z/r for z,r in zip(coeff,rr))==0
eta=F(1,20);delta=F(1);M=F(2);noise=F(1,1000);L=F(1,4)
# synthetic two-resolution test: a low positive line plus remote negative line and arbitrary Drude term.
K=lambda nu:3*eta*nu*nu/((nu*nu+eta*eta)*(nu*nu+4*eta*eta))
Cobs=F(1,3)*K(F(1,10))-F(1,2)*K(F(3))
remote=M*3*eta/delta**2
mass_lower=max(F(0),Cobs-noise-remote)*3*eta
assert 0<mass_lower<F(1,3)
# Actual two lines plus zero atom: exact cancellation at arbitrary signed atom.
D=F(-7,5)
S=lambda e:D/e+F(1,3)*e/(e*e+F(1,100))-F(1,2)*e/(e*e+9)
assert -S(eta)+2*S(2*eta)==Cobs
out={'exact_CAR_charpolys':'PASS','U':float(U),'g':float(g),'Omega':float(om),'effective_u':float(u),'dimer_charge_gap_lower':float(lo),'dimer_charge_gap_upper':float(hi),'dimer_gap_lower':float(fullgap),'exact_charge_gap_lower_rational':str(lo),'exact_charge_gap_upper_rational':str(hi),'exact_dimer_gap_lower_rational':str(fullgap),'finite_connected_radius_examples':[{'sites':v,'sufficient_tprime_upper_strict':float(r)} for v,r in zip(Vs,radii)],'transport_example':{'scope':'synthetic signed line measure, no material claim','eta':float(eta),'delta':float(delta),'TV_bound':float(M),'filter_value':float(Cobs),'error_allowance':float(noise),'positive_low_frequency_mass_lower':float(mass_lower),'actual_positive_low_mass':1/3,'three_resolution_coefficients':[str(v) for v in coeff]},'all_assertions_passed':True}
(O/'r13_bulk_transport.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
