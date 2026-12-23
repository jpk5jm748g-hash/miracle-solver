#!/usr/bin/env python3
"""Nonperturbative static finite-size shift using complement coercivity.
All endpoints rational, using the R07 uniform-sphere first-order bounds.
"""
from fractions import Fraction as F
from pathlib import Path
import json
from observables_r03 import outward,ru

def load(p):return json.loads(Path(p).read_text())

def shift(w,g,c,conv):
    # theta g >= w_hi / conv suffices to bound the minimum over P and Q.
    theta=w[1]/(conv*g);assert 0<theta<1
    fac=(1-theta)/(1-theta+c)
    return (fac*w[0],w[1]),fac,theta

def run():
    d=load('nuclear_r07_results.json');o=load('observables_r06_results.json');r=F(d['radius_fm'])/F(d['a0_fm']);Z=F(2);M=F('7294.29954171');mu=M/(M+1);conv=2*F('3289841960250000')/10**6
    U=F(o['energy_interval'][1]);beta=F(o['beta']);gN=beta-U;gI=F(3,2)*mu
    # Uniform sphere, max x-3x²/2+x⁴/2=(6 sqrt(3)-9)/8 < 7/40.
    R=ru(F(5,3))*r;shape=F(7,40);assert (6*ru(F(3))-9)/8<shape
    # For arbitrary spherical distribution r² W <= Z rms/4; uniform sphere tighter coefficient.
    wcoef=8*Z*min(r/4,R*shape) # W <= wcoef*T; T=sum p_i²/2, also single ion.
    # H>=a T - C(a), C=5/(2(1-a)) for exchange odd, or Z² mu/(2(1-a)) if ion kinetic reduced mass.
    # Ionic T defined as p²/2, H kinetic p²/(2mu), using lower comparison coefficient 1/mu-a.
    ca=[F(i,1000) for i in range(1,1000)]
    cN=max(a*gN/(beta+F(5,2)/(1-a)) for a in ca)
    Eion=-2*mu;betaI=-mu/2
    cI=max(a*gI/(betaI+2/(1/mu-a)) for a in ca)
    n=tuple(map(F,d['uniform_sphere_neutral_first_order_MHz']));i=tuple(map(F,d['uniform_sphere_ion_first_order_MHz']));N,fN,tN=shift(n,gN,wcoef/cN,conv);I,fI,tI=shift(i,gI,wcoef/cI,conv)
    B=(I[0]-N[1],I[1]-N[0]);old=tuple(map(F,d['all_spherical_positive_charge_full_ionization_NR_shift_MHz']))
    out={'scope':'illustrative static uniform sphere, fixed rms radius, not a nuclear model identification; theorem applies to any positive spherical density with the corresponding w bounds','relative_form_W_over_T':str(wcoef),'complement_T_coercivity_neutral':str(cN),'complement_T_coercivity_ion':str(cI),'neutral_first_order_MHz':outward(*n),'ion_first_order_MHz':outward(*i),'neutral_full_shift_MHz':outward(*N),'ion_full_shift_MHz':outward(*I),'full_ionization_shift_MHz':outward(*B),'neutral_first_to_full_factor':str(fN),'ion_first_to_full_factor':str(fI),'neutral_relaxation_upper_MHz':str((1-fN)*n[1]),'ion_relaxation_upper_MHz':str((1-fI)*i[1]),'old_general_full_ionization_MHz':outward(*old)}
    Path('nuclear_r08_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:list(map(float,map(F,v))) if isinstance(v,list) else float(F(v)) if k not in ['scope'] else v for k,v in out.items()},flush=True)
if __name__=='__main__':run()
