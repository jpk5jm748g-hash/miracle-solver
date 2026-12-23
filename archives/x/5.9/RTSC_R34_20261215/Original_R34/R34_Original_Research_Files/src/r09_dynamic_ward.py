#!/usr/bin/env python3
"""R09 finite-q dynamic Lindhard checks, f-sum identity, normal-state Ward cancellation.
Exact formulae on the continuum; mesh numbers are diagnostics, not certified continuum values.
"""
import json,math
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq
from pathlib import Path
B=3;hop=.8; KT=8.617333262145e-5*300;nu=2*math.pi*KT; Om=.112;lam=5.2;sx=.4;sy=2.6
BASE=Path(__file__).resolve().parent.parent
REF=json.loads((BASE/'results/r09_static_screen.json').read_text()); NF=REF['NF_eV_inverse'];mu=REF['mu_eV']
def theta(q,s):return 1+2*sum(math.exp(-.5*s*s*n*n)*math.cos(q*n) for n in range(1, max(25,int(math.ceil(16/s)))))
def H(q):return theta(q[0],sx)*theta(q[1],sy)*theta(q[2],sy)

N=128;x=2*np.pi*np.arange(N)/N-np.pi
ex=-2*hop*np.cos(x); eps=ex[:,None,None]+ex[None,:,None]+ex[None,None,:]
f=expit((mu-eps)/KT);g=f*(1-f)/KT
m=float((f*np.cos(x)[:,None,None]).mean())
chi0=float(2*B*g.mean())
rows=[]
shifts=[(0,0,0),(0,1,0),(0,2,0),(0,4,0),(0,8,0),(0,16,0),(0,24,0),(0,32,0),(0,48,0),(0,64,0), (1,0,0),(2,0,0),(4,0,0),(0,16,16)]
for sh in shifts:
 ep=np.roll(eps,shift=sh,axis=(0,1,2));fp=np.roll(f,shift=sh,axis=(0,1,2));de=ep-eps;df=f-fp
 d=np.divide(df,de,out=np.zeros_like(de),where=np.abs(de)>1e-10)
 mid=expit((mu-.5*(ep+eps))/KT);d=np.where(np.abs(de)<1e-10,mid*(1-mid)/KT,d)
 c0=float(2*B*d.mean()); cn=float(2*B*np.mean(df*de/(de*de+nu*nu)))
 Cnum=float(2*B*np.mean(df*de))
 qtheta=tuple(2*math.pi*s/N for s in sh); qphys=(qtheta[0]/4,qtheta[1],qtheta[2]);
 Cexact=16*B*hop*m*sum(math.sin(t/2)**2 for t in qtheta)
 h=H(qphys);d2=Om*Om*lam*h/NF
 ratio=(nu*nu+Om*Om)/(nu*nu+Om*Om+d2*(c0-cn))
 row={'q_theta_grid':sh,'q_phys_rad':qphys,'chi_static':c0,'chi_imag_first':cn,'chi_gap':c0-cn,
      'f_sum_numeric':Cnum,'f_sum_closed':Cexact,'f_sum_discrepancy':Cnum-Cexact,
      'H':h,'phonon_reference_overestimate_percent':100*(1-ratio),'dressed_over_reference':ratio,
      'bare_omega_eV':math.sqrt(Om*Om+d2*c0)}
 rows.append(row)
 assert c0>=0 and cn>=-1e-10 and cn<c0+1e-9
 assert abs(Cnum-Cexact)<2e-11

# The Ward identity is the thermodynamic derivative of the same periodic Bloch band.
# K_para_i=-2B <(-f') v_i^2>, K_dia_i=2B <f (d^2 epsilon/dk_i^2)>;
# exact cancellation by periodic integration by parts as N -> infinity.
vx=(8*hop*np.sin(x))[:,None,None];vy=(2*hop*np.sin(x))[None,:,None]
dxx=(32*hop*np.cos(x))[:,None,None];dyy=(2*hop*np.cos(x))[None,:,None]
para_x=-2*B*float(np.mean(g*vx*vx));dia_x=2*B*float(np.mean(f*dxx))
para_y=-2*B*float(np.mean(g*vy*vy));dia_y=2*B*float(np.mean(f*dyy))
ward={'paramagnetic_x':para_x,'diamagnetic_x':dia_x,'net_x':para_x+dia_x,
      'paramagnetic_y':para_y,'diamagnetic_y':dia_y,'net_y':para_y+dia_y}
# Analytic exact forward q -> 0, nu > 0: chi(q,i nu) -> 0 and chi(q,0) -> 2 NF.
hf=H((0,0,0));Rlim=(nu*nu+Om*Om)/(nu*nu+Om*Om*(1+2*lam*hf))
re={'scope':'R09 dynamic Lindhard and Ward: exact continuum identities plus finite-mesh regressions',
    'electron_theta_mesh_N':N,'chi0_mesh':chi0,'mu_from_N256':mu,'NF_from_N256':NF,
    'first_matsubara_eV':nu,'band_cos_expectation':m,
    'f_sum_formula':'2 B integral (f_k-f_kq)*Deltaepsilon dk = 16 B hop <f cos theta> sum_j sin^2(phase_j/2)',
    'forward_dressed_to_Einstein_ratio_exact_continuum':Rlim,'forward_suppression_percent':100*(1-Rlim),
    'finite_q':rows,'ward':ward,
    'caveat':'Ward cancellation is normal-state; positive Meissner kernel requires consistent superconducting vertex and free-energy minimizer.'}
(BASE/'results/r09_dynamic_ward.json').write_text(json.dumps(re,indent=2))
print(json.dumps({'first_matsubara_eV':nu,'forward_ratio':Rlim,'m':m,'ward':ward,
'selected_q':[{'q':r['q_theta_grid'],'chi0':r['chi_static'],'chinu':r['chi_imag_first'],'ratio':r['dressed_over_reference'],'bare':r['bare_omega_eV']} for r in rows]},indent=2))
