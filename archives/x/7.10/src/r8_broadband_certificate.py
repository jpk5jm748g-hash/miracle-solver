#!/usr/bin/env python3
"""R8: exact rational, continuum-frequency uniform swap-efficiency certificate.

Model scope: lossless, matched, identical straight Hooke prisms, exact axial
invariant subspace, finite distributed positive cross-springs. This checks
all frequencies and positive couplings in a stated RECTANGLE, not just a grid.
Only Fraction arithmetic is used to prove the decisive inequality.
"""
from __future__ import annotations
from fractions import Fraction as F
from decimal import Decimal, localcontext
import json
from math import factorial
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
ROOT.joinpath('results').mkdir(exist_ok=True)

def dec(v: F, digits: int=36) -> str:
    with localcontext() as context:
        context.prec=digits
        return str(Decimal(v.numerator)/Decimal(v.denominator))

def certificate():
    e=F(1,500)       # relative frequency tolerance
    d=F(1,10000)     # relative spring tolerance
    zmin=F(9918,10000)
    zmax=F(10082,10000)
    dz=F(82,10000)
    piupper=F(22,7)  # classical rational bound pi<22/7
    # z=sqrt(4(1+e_actual)^2 - 3(1+d_actual)).
    assert zmin**2 < 4*(1-e)**2 - 3*(1+d)
    assert zmax**2 > 4*(1+e)**2 - 3*(1-d)
    assert zmin<1<zmax and dz>=max(1-zmin,zmax-1)
    # q/b ranges, where q=2pi(1+e_actual), b=pi*z.
    rmin=2*(1-e)/zmax
    rmax=2*(1+e)/zmin
    assert rmin>1
    amin=(rmin+1/rmin)/2
    amax=(rmax+1/rmax)/2
    Abar=F(127,100)
    Adiff=F(1,50)
    assert amax<Abar
    assert max(abs(amin-F(5,4)),abs(amax-F(5,4)))<Adiff
    # B=(q^2-b^2)/(2qb)=(3(1+d_actual))/(4(1+e_actual)z).
    Bbar=F(19,25)
    Bmax=3*(1+d)/(4*(1-e)*zmin)
    assert Bmax<Bbar
    # |x| = |q-2pi|; |y| = |b-pi|.
    X=2*piupper*e
    Y=piupper*dz
    # EXACT identity (b+pi)(y-2x) = x(q-2b)-3pi^2 d_actual.
    D2=piupper*(4*e*(e+dz)+3*d)/(1+zmin)
    # zeta=cos(y)-i A sin(y), t_minus=-exp(-ix)/zeta.
    # |zeta|>=1, |r_minus|<= Bbar*Y.
    # |cos(y)-cos(x)| <= (x^2+y^2)/2.
    COS=(X*X+Y*Y)/2
    # |A sin(y)-sin(x)| <= 5/4 |y-2x|+3/2|x|
    #                            + |A-5/4||y| + (Abar|y|^3+|x|^3)/6.
    SIN=F(5,4)*D2+F(3,2)*X+Adiff*Y+(Abar*Y**3+X**3)/6
    # Exact identity from lossless energy balance:
    # 1-eta_swap = |1+t_minus|^2/4 + |r_minus|^2/2.
    # Bounding |1+t_minus|^2 using |zeta|>=1 obtains this FRACTION.
    LOSS=(COS*COS+SIN*SIN)/4 + (Bbar*Y)**2/2
    assert LOSS<F(3,10000), 'The claimed 99.97% band bound failed.'
    # Gaussian tolerance e.g. d_actual=(sum Z_j)/(12*50000):
    # On max|Z_j|<=5, d_actual<=1/10000. Union Chernoff bound
    # P(event)>=1-24 exp(-25/2)>9999/10000.
    taylor=sum((F(25,2)**j)/factorial(j) for j in range(18))
    assert taylor>240000
    # 24/e^(25/2) < 24/taylor < 1/10000.
    assert 24/taylor<F(1,10000)
    out={
      'theorem':'R8 uniform-in-frequency continuum axial channel-swap efficiency',
      'physical_scope':'lossless identical straight 3D Hooke prisms, lambda=0, mu=E/2; distributed positive axial cross springs, matched leads',
      'frequency_relative_bound':'1/500',
      'stiffness_relative_bound':'1/10000',
      'certified_eta_strict_lower':'9997/10000 (99.97 percent)',
      'certified_eta_rational_enclosure_of_lower_bound':dec(1-LOSS),
      'loss_rational_exact':str(LOSS),
      'loss_decimal_rational':dec(LOSS),
      'pi_upper_exact':'22/7',
      'z_lower_exact':str(zmin),'z_upper_exact':str(zmax),
      'bound_x':dec(X),'bound_y':dec(Y),'bound_y_minus_2x':dec(D2),
      'bound_A':dec(Abar),'bound_A_minus_5_4':dec(Adiff),
      'bound_B':dec(Bbar),'bound_cos_difference':dec(COS),
      'bound_imag_difference':dec(SIN),
      'gaussian_model':'12 i.i.d. standard normals Z_j, delta=sum(Z_j)/(12*50000)',
      'gaussian_probability_lower':'1-24 exp(-25/2) > 0.9999',
      'taylor_partial_sum_exp_25_over_2_17':dec(taylor),
      'all_checks_exact_Fraction':True
    }
    (ROOT/'results'/'r8_exact_broadband_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    return out

if __name__=='__main__':
    print(json.dumps(certificate(),indent=2))
