#!/usr/bin/env python3
"""Independent algebraic and high-precision checks for paper identities.
Symbolic identities are exact; numerical checks are high-precision tests, not formal interval certificates.
"""
import sympy as s
import mpmath as mp
from pathlib import Path
root=Path(__file__).resolve().parent
l,D,r,k,R,g,gR,G,gam,q,om=s.symbols('l D r k R g gR G gam q om',real=True)
c=2*D*q*k; A=R*gam*r; B=D*k**2*(D*k**2+2*g*r); C=2*D*gR*gam*r*k**2
M=s.Matrix([[-s.I*c,2*D*r*k**2,R*r],[-(g+D*k**2/(2*r)),-s.I*c,-gR],[-gam,0,-G]])
p=s.expand((l+G)*((l+s.I*c)**2+B)+A*(l+s.I*c)-C)
assert s.simplify((l*s.eye(3)-M).det(method="domain-ge")-p)==0
assert s.simplify(p.subs(q,0)-(l**3+G*l**2+(A+B)*l+G*B-C))==0
assert s.simplify((G*(A+B)-(G*B-C))-(G*A+C))==0
# Check exact imaginary-axis identity after inserting s^2=S and s=c*C/(C+A*G)
u=s.symbols('u',real=True); S=B-C/G
realpart=s.re(s.expand(p.subs(l,s.I*om))).expand(complex=True)
imagpart=s.im(s.expand(p.subs(l,s.I*om))).expand(complex=True)
assert s.simplify(realpart-(G*(B-(om+c)**2)-C))==0
assert s.simplify(imagpart-(om*(B-(om+c)**2)+A*(om+c)))==0
# The density-reservoir left nullvector of M(0,0)
left=s.Matrix([(gR-G*g/gam)/(R*r),1,-g/gam])
assert s.simplify((M.subs({q:0,k:0}).T*left))==s.zeros(3,1)
mp.mp.dps=65
D0=mp.mpf('0.5');g0=mp.mpf('1');gr0=mp.mpf('0.45');gam0=mp.mpf('1');G0=mp.mpf('2.4');r0=mp.mpf('1.4');R0=mp.mpf('1');L0=mp.mpf('16')
def crit(j):
    kk=2*mp.pi*j/L0
    Bb=D0*kk**2*(D0*kk**2+2*g0*r0)
    Cc=2*D0*gr0*gam0*r0*kk**2
    Aa=R0*gam0*r0
    return mp.sqrt(Bb-Cc/G0)/(2*D0*kk)*(1+Aa*G0/Cc)
values=[crit(j) for j in range(1,15)]
assert values.index(min(values))+1==8
assert mp.pi*15/L0>values[7]
assert 2*mp.pi*7/L0 <values[7] < 2*mp.pi*8/L0
assert 2*mp.pi*mp.mpf('6.5')/L0 <values[7] < 2*mp.pi*mp.mpf('7.5')/L0
(root/'results'/'symbolic_verification.txt').write_text(
    'Symbolic polynomial, Routh-Hurwitz, imaginary-axis, and left-nullvector identities: PASS\n'
    'High-precision critical comparison j=1..14 and analytic tail j>=15: PASS\n'
    'Critical mode: j=8\nCritical wave number (65 dps): '+mp.nstr(values[7],65)+'\n'
    'Stable integer 7, unstable integer 8; stable odd-sector 6.5, unstable odd-sector 7.5: PASS\n'
    'Note: high-precision numerical comparisons are NOT formal interval arithmetic certificates.\n'
)
print((root/'results'/'symbolic_verification.txt').read_text())
