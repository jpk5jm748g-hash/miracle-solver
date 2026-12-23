#!/usr/bin/env python3
"""Entirely rational complex Taylor certificate of exact 3D axial benchmark.
No floating-point calculation enters the interval proof. Case E=1-i/20,
omega=rho=E0=1, L=2. Uses |1/E|<1 to bound complex sine/cosine tails.
"""
from fractions import Fraction as F
import math, json
from pathlib import Path
from dataclasses import dataclass

@dataclass(frozen=True)
class QZ:
    r: F = F(0)
    i: F = F(0)
    def __add__(self,other):
        if not isinstance(other,QZ):other=QZ(F(other))
        return QZ(self.r+other.r,self.i+other.i)
    __radd__=__add__
    def __neg__(self):return QZ(-self.r,-self.i)
    def __sub__(self,other):return self+-other if isinstance(other,QZ) else self+QZ(-F(other))
    def __mul__(self,other):
        if not isinstance(other,QZ):other=QZ(F(other))
        return QZ(self.r*other.r-self.i*other.i,self.r*other.i+self.i*other.r)
    __rmul__=__mul__
    def sqabs(self):return self.r*self.r+self.i*self.i

def run():
    z=QZ(F(400,401), F(20,401)) # 1/(1-i/20)
    imag=QZ(F(0),F(1)); N=20
    C=QZ();H=QZ(); p=QZ(F(1))
    for n in range(N+1):
        C=C+p*F((-1)**n*2**(2*n),math.factorial(2*n))
        H=H+p*F((-1)**n*2**(2*n+1),math.factorial(2*n+1))
        p=p*z
    Den=2*imag*C+(QZ(F(1))+z)*H
    # complex tail abs summands bounded by corresponding real tails since |z|<1
    errC=F(2**(2*N+2),math.factorial(2*N+2)) / (1-F(4,(2*N+3)*(2*N+4)))
    errH=F(2**(2*N+3),math.factorial(2*N+3)) / (1-F(4,(2*N+4)*(2*N+5)))
    errDen=2*(errC+errH) # |1+z|<2
    s=Den.sqabs()
    assert F(9,4)<s<9
    epsS=6*errDen+errDen**2 # |Den|<3, actual |den-denN| <errDen
    assert s-epsS>0
    Tlower=4/(s+epsS); Tupper=4/(s-epsS)
    assert Tlower>F(9054188,10**7)
    assert Tupper<F(9054189,10**7)
    # Rational bounds on |H|² (using |H_N|<3)
    sh=H.sqabs();assert sh<9
    epsH=6*errH+errH**2
    numerator=(QZ(F(1))-z).sqabs()
    Rlower=numerator*(sh-epsH)/(s+epsS)
    Rupper=numerator*(sh+epsH)/(s-epsS)
    assert Rlower>F(4695,10**7) # 0.0004695
    assert Rupper<F(4696,10**7) # 0.0004696
    Alower=1-Tupper-Rupper
    Aupper=1-Tlower-Rlower
    assert Alower>F(941115,10**7) # 0.0941115
    assert Aupper<F(941119,10**7) # 0.0941119
    out={'case':'E*=1-i/20; rho=omega=E0=1; L=2; Q=400/401+20i/401; N=20',
        'method':'exact Gaussian-rational Taylor sums for cos(kL) and sin(kL)/k; geometric majorants of tails',
        'taylor_truncation_N':N,'D_center_modulus_sq_interval': [float(s-epsS),float(s+epsS)],
        'rigorous_rational_transmission_bound':['9054188/10000000','9054189/10000000'],
        'rigorous_rational_reflection_bound':['4695/10000000','4696/10000000'],
        'rigorous_rational_absorption_bound':['941115/10000000','941119/10000000'],
        'finite_sums_are_exact_Fraction':True,'complex_taylor_remainder_bound_float_for_readability':float(errDen)}
    path=Path(__file__).resolve().parents[1]/'results'/'r4_exact_rational_certificate.json'
    path.write_text(json.dumps(out,indent=2))
    print('PASS exact rational interval on T, R, A; no floats in proof')
    print(json.dumps(out,indent=2))
    return out
if __name__=='__main__':run()
