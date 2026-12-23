#!/usr/bin/env python3
"""Static uniform-sphere example: localized trial density modulus instead of global Laplacian estimate."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json,time
import helium_r04 as h4
import hylleraas_cert as h
from tail_force_r09 import perim,trace_poly
from observables_r03 import rl,ru,outward
from gaussian_helium import PI,scale,mul
from odd_rellich_r06 import transfer
from nuclear_r08 import shift

def main():
    st=time.monotonic();path='he_r04_22_1_finite.json';a=json.loads(Path(path).read_text());z=F(a['zeta']);h4.r3.configure(z)
    f={tuple(k):c for k,c in zip(a['exponents'],a['coefficients']) if c};g=h4.plus((perim(f),1),(trace_poly(f),-1));assert all(i+j>=1 for i,j,k in g)
    den=h.I(h4.oldmul(h4.pmul(f,f),h.dict_poly(h.w)));num=h4.oldmul(h4.pmul(g,g),{(1,1,0):1,(1,0,1):1,(0,1,1):1,(0,0,2):1})
    Z=F(2);r=F('1.6785')/F('52917.7210544');R=ru(F(5,3))*r;Rlo=rl(F(5,3))*r
    # W<=Z/r1; e^(-2z (1+v)p)<=1 on p<=R. Integrate nonnegative squared polynomial before summing exact monomial integrals.
    val=sum(v*F(factorial(i)*factorial(j),factorial(i+j+1))*R**(i+j+2)/(i+j+2)*factorial(k)/(2*z)**(k+1) for (i,j,k),v in num.items())*4*Z/den
    assert val>=0
    o=json.loads(Path('observables_r06_results.json').read_text());C=tuple(map(F,o['contact_nuclear_exact']));tr=F(json.loads(Path('tail_force_r09_results.json').read_text())['trace_error_upper']);Cphi=(ru(C[1])+tr)**2
    beta=F('-2.070956');L,U,A,Y,X=transfer(a,beta)
    w0=scale(PI,2*Z*r*r/3);conv=2*F('3289841960250000')/10**6
    # Per-nucleus W-weighted norm: trial damped difference, damping mismatch, true-minus-trial modulus.
    d=ru(val)+z*R*ru(w0[1]*Cphi)+2*X*ru(Z*R**3/24)
    c=mul(w0,C);N=(2*max(F(0),rl(c[0])-d)**2*conv,2*(ru(c[1])+d)**2*conv)
    rem=2*(2*ru(c[1])*d+d*d)*conv
    old=json.loads(Path('nuclear_r08_results.json').read_text());gN=beta-F(json.loads(Path('energy_r08_trial.json').read_text())['upper']);wcoef=F(old['relative_form_W_over_T']);co=max(t*gN/(beta+F(5,2)/(1-t)) for t in (F(i,1000) for i in range(1,1000)));Nfull,fac,_=shift(N,gN,wcoef/co,conv)
    I=tuple(map(F,old['ion_full_shift_MHz']));Ishift=(I[0]-Nfull[1],I[1]-Nfull[0]);out={'source':path,'trial_local_damped_weight_norm_squared_upper':str(val),'localized_weighted_difference_norm_upper':str(d),'first_order_neutral_MHz':outward(*N),'first_order_contact_remainder_upper_MHz':str(rem),'neutral_full_MHz':outward(*Nfull),'ion_full_MHz':outward(*I),'ionization_full_MHz':outward(*Ishift),'neutral_relaxation_upper_MHz':str((1-fac)*N[1]),'scope':'illustrative uniform sphere, central fixed radius, static nonrelativistic shift only'}
    Path('nuclear_r09_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:list(map(float,map(F,v))) if isinstance(v,list) else float(F(v)) if 'upper' in k else v for k,v in out.items()},flush=True);print('seconds',time.monotonic()-st,flush=True)
if __name__=='__main__':main()
