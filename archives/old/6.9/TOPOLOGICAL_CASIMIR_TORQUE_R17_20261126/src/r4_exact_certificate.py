#!/usr/bin/env python3
"""R4 exact Fraction-only certificates for full finite-contrast Maxwell-Lifshitz torque.

All sign-deciding operations use integers and Fraction, including rigorous
exponential bounds and polynomial geometric-series sums. The derivation of the
operator inequalities is given in the cumulative R4 manuscript.
No floating point result decides the sign.
"""
from __future__ import annotations
from fractions import Fraction as F
from math import factorial, isqrt, pi
from pathlib import Path
import argparse,json

def exact_sqrt_upper(x: F, denominator: int=10**6)->F:
    assert x>=0
    y=x.numerator*denominator**2
    m=isqrt(y//x.denominator)
    if m*m*x.denominator<y:m+=1
    upper=F(m,denominator)
    assert upper**2>=x
    return upper

def convolve(a,b):
    z=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z

def power_sums_0to4(q: F):
    assert 0<q<1
    return [q/(1-q),q/(1-q)**2,q*(1+q)/(1-q)**3,
            q*(1+4*q+q*q)/(1-q)**4,
            q*(1+11*q+11*q*q+q**3)/(1-q)**5]

def certify(d:F,chi:F,z_min:F,exponent_M:int,claim:F,exponent_N:int=23):
    R=F(1,2); a=F(3,100); b=F(3,200);rb=F(3,50)
    ell=a+rb;g=d-R-a-rb;T=300;assert g>0
    t=R/d;r=(d/g)**6
    gamma=(1+2*t*t)/(1-t*t)**4
    mu=max(a*a,b*b)/(4*R)
    nu=(a*a+b*b)/4+F(3,5)*rb*rb
    I4=(1+9*t*t+9*t**4+t**6)/(1-t*t)**7
    E_shape=I4/d**2*(96*mu*(d+R)+336*nu/(1-ell/(d-R))**8)
    # 1/sqrt(2) < 71/100 (exact: 2*71^2>100^2).
    one_sqrt2_ub=F(71,100)
    assert 2*one_sqrt2_ub**2>1
    # Static rms projections of nK e_y and nK e_z.
    a0=F(1,2);b0=one_sqrt2_ub
    yrms=(R+a)*one_sqrt2_ub+rb
    zrms=a+rb
    Y=a0+3*yrms/g;Z=b0+3*zrms/g
    P=exact_sqrt_upper(Y*Y+Z*Z)
    # Global Hilbert--Schmidt spectrum (R2), for all Matsubara modes.
    q0=F(22,7)*chi*chi*R*a*b*rb**3/g**6
    assert q0<F(1,10**10)
    # n=0 all-orders self-dressing + round-trip *exact* upper bound.
    E_scatt=2*r*(4*chi*Y*P+2*chi*Y**2+2*q0/(1-q0)*Y*(P+chi*Y))
    # Lower bound on z = 2 pi kBT g/(hbar c) from exact/strict constants.
    kB=F(1380649,10**29)
    hbar_ub=F(1055,10**37)
    c_ub=3*10**8
    pi_lb=F(157,50)
    z_lb=2*pi_lb*kB*T*(g/10**6)/(hbar_ub*c_ub)
    assert z_lb>z_min, (float(z_lb),float(z_min))
    # Positive Taylor sum proves e^(2 z_min)>M, hence e^(-2 z_min)<1/M.
    exp_lb=sum((2*z_min)**j/factorial(j) for j in range(exponent_N+1))
    assert exp_lb>exponent_M
    q=F(1,exponent_M)
    # a(x)=1+x+x^2; b(x)=3+3x+x^2. Optical-axis projected norms.
    Uy=[F(1,2)+3*yrms/g,F(1,2)+3*yrms/g,F(1,2)+yrms/g]
    Uz=[one_sqrt2_ub+3*zrms/g,one_sqrt2_ub+3*zrms/g,one_sqrt2_ub+zrms/g]
    # Bound sqrt(Uy^2+Uz^2) <= Uy+Uz, giving a positive quartic.
    poly=[(1+chi)*v+w for v,w in zip(convolve(Uy,Uy),convolve(Uy,Uz))]
    assert len(poly)==5 and all(x>0 for x in poly)
    sums=power_sums_0to4(q)
    E_high=8*r/(1-q0)*sum(poly[k]*z_min**k*sums[k] for k in range(5))
    margin=gamma-E_shape-E_scatt-E_high
    assert margin>claim,(d,chi,float(margin),float(claim))
    return {
      'd_um':str(d),'chi':str(chi),'T_K':T,'z_min':str(z_min),
      'exp_lower_Taylor_degree':exponent_N,'exp_lower_exceeds_integer':exponent_M,
      'claim_fraction':str(claim),'exact_sign':True,
      'exact_fractions':{k:str(v) for k,v in [('gamma',gamma),('I4',I4),
        ('Y_upper',Y),('Z_upper',Z),('sqrt_Y2_Z2_upper',P),('q0_upper',q0),
        ('E_shape',E_shape),('E_scatt',E_scatt),('E_high',E_high),
        ('z_SI_lower',z_lb),('exp_Taylor_lower',exp_lb),('strict_margin',margin)]},
      'display_decimal':{k:float(v) for k,v in [('gamma',gamma),('shape',E_shape),
        ('scattering',E_scatt),('high_modes',E_high),('margin',margin),('claim',claim)]}
    }

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=None);args=p.parse_args()
    specs=[
      (F(13,2),F(1,50),F(9713,2000),16500,F(11,100),23),
      (F(7),F(1,50),F(21,4),36000,F(3,8),20),
      (F(7),F(3,100),F(21,4),36000,F(13,50),20)
    ]
    rec=[certify(*x) for x in specs]
    kB=1.380649e-23
    VA=2*pi*pi*.5e-6*.03e-6*.015e-6
    VB=4*pi/3*(.06e-6)**3
    for r in rec:
        d=float(F(r['d_um']))*1e-6;chi=float(F(r['chi']))
        ref=kB*300*chi**2*VA*VB/(64*pi*pi*d**6)
        r['display_decimal']['tau_ref_Nm']=ref
        r['display_decimal']['proved_lower_Nm']=float(F(r['claim_fraction']))*ref
        print(f"PASS d={r['d_um']} um chi={r['chi']}: gamma={r['display_decimal']['gamma']:.12f}, "
              f"geometry={r['display_decimal']['shape']:.12f}, "
              f"scattering={r['display_decimal']['scattering']:.12f}, "
              f"high={r['display_decimal']['high_modes']:.12f}, "
              f"strict margin={r['display_decimal']['margin']:.12f} "
              f"> {r['claim_fraction']}, lower_Nm={r['display_decimal']['proved_lower_Nm']:.9e}")
    out={'title':'R4 rigorous all-orders mirror-odd torque certificates',
         'date_KST':'2026-11-12',
         'derivation':'Maxwell Fredholm determinant; exact director RMS projections; analytic I4 circle-average; exact rational Matsubara majorant.',
         'certificates':rec,
         'scope':'Hypothetical passive local Lorentz model, finite 3D solid torus, spherical uniaxial probe. Not a fabricated/observed device.',
         'not_claimed':['exact contrast sign at 2,4,6 um with chi=0.02',
                        'interval-certified full 6D Born floating-point integral',
                        'direct all-orders finite-contrast T-matrix simulation',
                        'measurable torque or topological quantization']}
    if args.out:
        args.out.parent.mkdir(parents=True,exist_ok=True)
        args.out.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    print('ALL R4 CERTIFICATES: PASS, exact-rational sign decisions')
if __name__=='__main__':main()
