#!/usr/bin/env python3
"""Finite-mass point-Coulomb trial: electron-only spin-independent Breit-Pauli expectation.
No nuclear recoil matching, spin terms, or higher orders are included.
"""
from fractions import Fraction as F
from pathlib import Path
import json,time
import helium_r04 as r
import hylleraas_cert as h
from response_r05 import m,plus,s,u,t,r1,r2,r12,w,deriv
from vector_tail_r05 import lap1
from odd_rellich_r06 import transfer
from observables_r04 import contacts,trace
from observables_r03 import rl,ru,outward
from gaussian_helium import PI,add,mul,scale

def shift(p,j):return {(a,b+j,c):v for (a,b,c),v in p.items()}
def eval_trial(a):
    z=F(a['zeta']);r.r3.configure(z);f={tuple(k):F(c) for k,c in zip(a['exponents'],a['coefficients']) if c};den=h.I(m(r.pmul(f,f),w));D1,D2,C=deriv(f,z)
    lap=scale(h.norm_h2(lap1(f,z)),1/den)
    # < grad1 phi, [I/u + uu^T/u^3] grad2 phi >, common angular normalization.
    # After multiplying measure w, dot products reduce to explicit rational monomials.
    st=m(s,t);u2=m(u,u);D=m(s,s); # r1^2+r2^2-u^2
    R=plus((m(r1,r1),1),(m(r2,r2),1),(u2,-1))
    q=plus((m(r.pmul(D1,D2),R),F(1,2)),(shift(m(r.pmul(D1,D2),plus((m(st,st),1),(m(u2,u2),-1))),-2),F(1,4)),(shift(m(r.pmul(C,D2),m(r1,plus((st,1),(u2,-1)))),-1),1),(shift(m(r.pmul(C,D1),m(r2,plus((st,1),(u2,1)))),-1),-1),(m(r.pmul(C,C),r12),-2))
    oo=F(0)
    for (i,j,k),v in q.items():
        if k%2:continue
        assert j+k+2>0 and i+j+k+2>=0
        oo+=v*h.J(i,j,k)
    oo/=den
    return den,lap,oo,contacts(f,den,z)

def main():
    st=time.monotonic();path='he_r04_22_1_finite.json';a=json.loads(Path(path).read_text());den,lap,oo,C=eval_trial(a)
    b=F('-2.070956');L,U,A,Y,X=transfer(a,b)
    # T is electron kinetic.  Each one-electron Laplacian norm error <=2||T d||.
    lapI=(max(F(0),rl(lap[0])-2*X)**2,(ru(lap[1])+2*X)**2)
    # spin-independent orbit-orbit quadratic form. Exchange ensures bilinear symmetry on real odd states.
    # Hardy: |B(f,g)| <=4 sqrt(2)||T f|| ||grad_2 g||.
    # ||T phi|| <= (||Delta1 phi||+||Delta2 phi||)/2 = ||Delta1 phi||, odd exchange symmetry.
    # two equal cross terms: 16 ||T phi|| Y; quadratic: 8 X Y.
    oo_err=16*ru(lap[1])*Y+8*X*Y
    Ctrue=tuple(map(F,json.loads(Path('observables_r06_results.json').read_text())['contact_nuclear_exact']))
    # Electron-electron contact vanishes for exchange-odd spatial state.
    mv=scale(lapI,-F(1,4));dar=scale(mul(PI,Ctrue),2);orb=scale((oo-oo_err,oo+oo_err),-F(1,2));total=add(add(mv,dar),orb)
    trial=add(add(scale(lap,-F(1,4)),scale(mul(PI,C),2)),(-oo/2,-oo/2))
    conv=2*F('3289841960250000')/10**6*F('0.0072973525643')**2
    out={'source':path,'beta':str(b),'lap1_trial_norm_squared':outward(*lap),'orbit_bilinear_trial':outward(oo,oo),'contact_trial':outward(*C),'mass_velocity_coefficient':outward(*mv),'nuclear_Darwin_coefficient':outward(*dar),'orbit_orbit_coefficient':outward(*orb),'total_electron_only_coefficient':outward(*total),'trial_total_coefficient':outward(*trial),'total_electron_only_MHz':outward(*scale(total,conv)),'orbit_bilinear_error_upper':str(oo_err),'scope':'static electron-only spin-independent order m alpha^4 on finite-mass state, NOT full matched relativistic or QED correction'}
    Path('breit_r09_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:list(map(float,map(F,v))) if isinstance(v,list) else float(F(v)) if k.endswith('upper') else v for k,v in out.items()},flush=True);print('seconds',time.monotonic()-st,flush=True)
if __name__=='__main__':main()
