#!/usr/bin/env python3
"""Analytic-model regression and exact optimization examples. Not DFT or experiment."""
import json, math, platform, sys
from pathlib import Path
import numpy as np
from scipy.constants import c, h, hbar, k, epsilon_0, elementary_charge, atomic_mass
from scipy.optimize import brentq
from scipy.stats import skellam
import mpmath as mp
ROOT=Path(__file__).resolve().parent

def material():
    # 3C-SiC literature optical parameters; coarse cubic optical branch, not FCC atomic IFCs.
    a=4.3596e-10; wt=2*math.pi*c*100*796; wl=2*math.pi*c*100*973; gamma=2*math.pi*c*100*4
    epsinf=6.52; beta=1530.; n=4/a**3; mass=atomic_mass*28.085*12.011/(28.085+12.011)
    zeff=math.sqrt(epsilon_0*epsinf*mass*(wl*wl-wt*wt)/n)/elementary_charge
    bmin=wt*wt-12*beta*beta/a**2
    assert bmin>0
    rows=[]
    for ka in [.01,.1,.5,1.,math.pi]:
        kv=ka/a; ell=4/a**2*math.sin(ka/2)**2; delta=beta**2*(kv**2-ell); bd=beta**2*a*a*kv**4/12
        assert -1e-13*bd<=delta<=bd*(1+1e-9)
        rows.append({'ka':ka,'discrete_LO_cm-1':math.sqrt(wl*wl-beta*beta*ell)/(2*math.pi*c*100),'continuum_LO_cm-1':math.sqrt(wl*wl-beta*beta*kv*kv)/(2*math.pi*c*100),'squared_freq_error_relative':delta/wl**2,'upper_relative':bd/wl**2})
    return dict(lattice_spacing_m=a,LO_rad_s=wl,TO_rad_s=wt,gamma_rad_s=gamma,epsinf=epsinf,beta_m_s=beta,effective_charge_e=zeff,primitive_pair_density_m3=n,lower_bare_stiffness_rad2_s2=bmin,lower_bare_frequency_cm_1=math.sqrt(bmin)/(2*math.pi*c*100),low_k_rows=rows)

def sidebands():
    # Independent boson / displaced oscillator. Local e-ph coupling exact.
    E=h*c*100*973/elementary_charge; T=400.; n=1/math.expm1(E*elementary_charge/(k*T)); S=1.; lamplus=S*(n+1); lamminus=S*n
    m=np.arange(-6,7); p=skellam.pmf(m,lamplus,lamminus)
    M=12
    def chernoff(ap,am):
        # upper P(X>=M+1), optimal e^t>1 for threshold above the mean.
        z=(M+1+math.sqrt((M+1)**2+4*ap*am))/(2*ap)
        return math.exp(ap*(z-1)+am*(1/z-1)-(M+1)*math.log(z))
    # interval evaluation of a fixed rational Chernoff argument, sufficient for rigorous bound
    iv=mp.iv; iv.dps=45; I=lambda s:iv.mpf(str(s)); Ei=I('6.62607015e-34')*I(299792458)*I(100)*I(973); ni=1/(iv.exp(Ei/(I('1.380649e-23')*I(400)))-1)
    ap=ni+1; am=ni; zp=I(12); zm=I(500)
    bd=iv.exp(ap*(zp-1)+am*(1/zp-1)-(M+1)*iv.ln(zp))+iv.exp(am*(zm-1)+ap*(1/zm-1)-(M+1)*iv.ln(zm))
    return dict(Ephonon_eV=E,T_K=T,S=S,nbar=n,mean=S,variance=S*(2*n+1),p_m={str(i):float(v) for i,v in zip(m,p)},M=M,chernoff_optimized_float=chernoff(lamplus,lamminus)+chernoff(lamminus,lamplus),chernoff_fixed_argument_upper=float(np.nextafter(float(bd.b),np.inf)))

def design(A):
    # fixed footprint; select robust lower active QS coefficient, no claim of actual SiC Casimir force
    dmin,dmax=10e-9,100e-9; Es=1e10; Ls=1e-7; kap=1.; deltaT=100.; safety=2.; stress=5e7; phicap=.05; C=math.pi**2*hbar*c/240; b=kap*deltaT/Ls
    B5=4*safety*C*Ls/Es; B4=C/stress; crossover=B5/B4
    min5=(B5*(1-phicap)/phicap)**(1/5); min4=(B4*(1-phicap)/phicap)**(1/4); l=max(dmin,min5,min4); r=dmax
    assert l<=r
    def vals(d):
        ph=max(B5/(d**5+B5),B4/(d**4+B4)); active=(1-ph)*A/d**2; leak=b*ph
        return dict(gap_nm=d*1e9,fill=ph,active_W_m2=active,bypass_W_m2=leak,score_W_m2=active-leak)
    candidates=[l,r];
    for n,B,lo,hi in [(5,B5,l,min(r,crossover)),(4,B4,max(l,crossover),r)]:
        if lo>hi:continue
        candidates.extend([lo,hi]); F=lambda d:2*A*d**(n-2)-(n-2)*A*B/d**2-n*b*B
        if F(lo)<0<F(hi):candidates.append(brentq(F,lo,hi,xtol=1e-20))
    opt=max([vals(d) for d in candidates],key=lambda r:r['score_W_m2']); assert opt['fill']<=phicap+1e-12
    # exact-decimal bounds on derivative root for active 4th-power branch; check dominance.
    iv=mp.iv;iv.dps=45;I=lambda v:iv.mpf(str(v)); Aiv=I(A); Civ=iv.pi*I('6.62607015e-34')*I(299792458)/480; Biv=Civ/I(stress); biv=I(b)
    center=opt['gap_nm']; lo=f'{center-0.00001:.8f}'; hi=f'{center+0.00001:.8f}';
    if min(candidates)<center*1e-9<max(candidates) and center*1e-9>crossover:
        F=lambda nm:2*Aiv*(I(nm)*I('1e-9'))**2-2*Aiv*Biv/(I(nm)*I('1e-9'))**2-4*biv*Biv
        assert F(lo).b<0 and F(hi).a>0
        opt['gap_bracket_nm']=[lo,hi]
    return dict(A_W= A,Es_Pa=Es,support_length_m=Ls,kappa_W_mK=kap,stress_Pa=stress,margin=safety,fill_cap=phicap,crossover_nm=crossover*1e9,feasible_min_nm=l*1e9,optimal=opt,candidates=[vals(d) for d in sorted(set(candidates))],scope='heat-benefit score active transfer minus bypass; not net electric power. Prescribed perfect-conductor load, constant properties and electrostatic optical law.')

if __name__=='__main__':
    cert=json.loads((ROOT/'qs_certificate_v4.json').read_text()); lo,hi=cert['certificates'][-1]['flux_10nm_W_m2_interval']; A=math.floor(lo)*1e-16
    out={'environment':{'python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'mpmath':mp.__version__},'material':material(),'sidebands':sidebands(),'design':design(A)}
    (ROOT/'v4_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
