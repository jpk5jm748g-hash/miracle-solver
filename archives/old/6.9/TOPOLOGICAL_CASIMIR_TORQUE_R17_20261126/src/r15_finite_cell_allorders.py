#!/usr/bin/env python3
"""Exact rational finite-period sign, including all self and cross scattering.
All lengths in micrometres. Uses the R14 coefficient and Hessian lemmas.
The proof of the mixed derivative estimate is in the R15 manuscript.
"""
from fractions import Fraction as F
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
p,ph=F(333,106),F(355,113)
D,g=F(259,100),F(141,100)
V=F(5356,10**6); wlo=F(2,1000); whi=F(201,100000)
VAlo=F(2)*p*p*F(1,2)*F(3,100)*F(3,200)
VAhi=F(2)*ph*ph*F(1,2)*F(3,100)*F(3,200)
VBlo=F(4,3)*p*F(3,50)**3; VBhi=F(4,3)*ph*F(3,50)**3
assert VAhi+VBhi<V and wlo*wlo<VAlo*VBlo and whi*whi>VAhi*VBhi
s3=F(7,4); assert s3*s3>3
# For the static full vector cross kernel use the Frobenius norm sqrt(6)/r^3.
C0=F(49,20)*whi/(4*p*g**3)
assert F(49,20)**2>6
# kappa_1 > 0.8 per micrometre (all bounds are rational).
klo=2*p*F(1380649,10**29)*300/(F(1055,10**37)*299792458*10**6)
assert klo>F(4,5)

def bounds(e,L,margin):
    e,L,margin=map(F,(e,L,margin)); r=1/(1-e)
    c=1/(3*L**3); h=1122*D**2/(L-D)**5/(4*p)
    b=c+h; delta=s3*V*b; dc=s3*whi*b; C=C0+dc
    E1=2*r**3*C0*s3*V*h
    E2=(2*r**3*dc+6*r**4*e*C*delta)*delta/2
    # exp(u/2) >= 1+u/2+u^2/8, so (3+3u+u^2)exp(-u) <= 8exp(-u/2).
    # exp(1)>2. q bounds exp(-kappa_1(L-D)/2).
    exponent=(F(2,5)*(L-D)).__floor__(); q=F(1,2**exponent)
    Msum=208/(L-D)**3*q/(1-q)**2
    assert Msum<1
    # F_n<=3/g^3 and M_n<=1, hence cross norm<=Cpos.
    Cpos=s3*whi*(3/g**3+1)/(4*p)
    Epos=4*r**3*Cpos*s3*V*Msum/(4*p)
    lead=wlo*wlo*margin/(3*L**3)
    # all values normalized by k_B T x y / 2
    absdiff=2*r**3*C*delta+Epos
    normalized_absdiff=absdiff*32*ph**2*F(2)**6/(wlo*wlo)
    return {'absolute_torque_difference_over_tau_ref_upper':normalized_absdiff,'lead':lead,'image_shape_error':E1,'nonlinear_path_error':E2,'positive_frequency_error':Epos,'remaining':lead-E1-E2-Epos,'relative_error':(E1+E2+Epos)/lead}

def main():
    cases=[(F(1,50),F(900),F(1,400)),(F(33,1000),F(4000),F(1,7000))]
    out=[]
    for e,L,m in cases:
        z=bounds(e,L,m)
        print('eps',e,'L',L,'relative error',float(z['relative_error']),'margin',float(z['remaining']))
        assert z['relative_error']<1
        # choose deliberately conservative fractional margins
        if e==F(1,50): assert z['relative_error']<F(2,3) and z['absolute_torque_difference_over_tau_ref_upper']<F(65,10**7)
        else: assert z['relative_error']<F(4,5)
        out.append({'contrast_ceiling':str(e),'period_threshold_um':str(L),'R14_Qprime_margin':str(m),'exact':{k:str(v) for k,v in z.items()},'display':{k:float(v) for k,v in z.items()}})
    (ROOT/'results/r15_finite_cell_allorders.json').write_text(json.dumps({'scope':'R14 coefficient plus R15 mixed-resolvent path bound; all thermal modes and all scattering orders; cubic zero-mean static potential','cases':out},indent=2)+'\n')
    print('R15 finite-period all-orders sign exact certificate PASS')
if __name__=='__main__':main()
