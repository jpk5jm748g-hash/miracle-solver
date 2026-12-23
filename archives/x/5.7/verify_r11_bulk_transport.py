#!/usr/bin/env python3
"""R11 exact symbolic checks: full-model energy comparisons, high-order Abel filters,
Gaussian fluence. Illustrative floating values are not certificates of material data.
The proof of the full-model inequalities is analytic in manuscript.tex.
"""
import json, math, platform, sys
from fractions import Fraction as F
from pathlib import Path
import sympy as s
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path('results'); out.mkdir(exist_ok=True)
x=s.symbols('x',positive=True)
filters=[]
for n in range(2,9):
    r=[s.Integer(2)**j for j in range(n)]
    b=[-rj/s.prod(rk**2-rj**2 for k,rk in enumerate(r) if k!=j) for j,rj in enumerate(r)]
    C=1/sum(b); a=[s.factor(C*v) for v in b]
    assert C>0 and sum(a)==1 and sum(aj/rj for aj,rj in zip(a,r))==0
    for k in range(n-2): assert sum(aj*rj**(2*k+1) for aj,rj in zip(a,r))==0
    assert s.cancel(sum(aj*rj/(x+rj*rj) for aj,rj in zip(a,r))-C*x/s.prod(x+rj*rj for rj in r))==0
    moment= None if n==2 else -sum(aj*rj*j for j,(aj,rj) in enumerate(zip(a,r)))
    if moment is not None: assert moment>0
    rows=[]
    for eta in map(s.Rational,['.1','.05','.01']):
        U=s.Integer(8)
        S=[1/(2*rj*eta)-rj*eta/(2*(U*U+(rj*eta)**2)) for rj in r]
        val=sum(aj*sj for aj,sj in zip(a,S))
        assert val==-C*eta**(2*n-3)*U**2/(2*s.prod(U*U+(rj*eta)**2 for rj in r))
        flat=sum(float(aj)*math.atan(1/float(rj*eta)) for aj,rj in zip(a,r))
        rows.append({'eta':float(eta),'pair_line_abs':float(abs(val)),'unit_band_density':flat})
    filters.append({'n':n,'C':str(C),'coefficients':[str(v) for v in a],'noise_l1':str(sum(map(abs,a))),'first_moment_over_eta_log2':None if moment is None else str(moment),'tail_power':2*n-3,'examples':rows})
# Verify local two-site off-diagonal block exactly with canonical Fock signs.
# Sites 0,1; spin up indices 0,1; spin down indices 2,3.
def defect(i,b): return (((b>>i)&1)+((b>>(i+2))&1)-1)**2
def hop(b,i,j):
    if not ((b>>j)&1) or ((b>>i)&1): return None
    lo,hi=sorted((i,j)); sign=(-1)**((b&((1<<hi)-(1<<(lo+1)))).bit_count())
    return b^(1<<i)^(1<<j),-sign
T=s.zeros(16)
for b in range(16):
    for i,j in [(0,1),(1,0),(2,3),(3,2)]:
        m=hop(b,i,j)
        if m is not None:T[m[0],b]+=m[1]
ss=[b for b in range(16) if defect(0,b)==defect(1,b)==0]
dh=[b for b in range(16) if defect(0,b)==defect(1,b)==1 and b.bit_count()==2]
B=T.extract(dh,ss)
assert set((B.T*B).eigenvals())=={0,4}
for b in range(16):
    for c in range(16):
        if T[c,b]!=0 and defect(0,b)+defect(1,b)!=defect(0,c)+defect(1,c):
            assert (b in ss and c in dh) or (b in dh and c in ss)
# Gaussian fluence identity: sum of coefficients of exp(-w^2) and non-exponential terms.
w=s.symbols('w',real=True)
exp=s.exp(-w*w)
term1=(1+(1-2*w*w)*exp)/4
term2=w*w*exp
term3=w*w*(1-exp)/2
assert s.simplify(term1+term2+term3-(1+2*w*w+exp)/4)==0
# Uniform full-model LF comparison and defect-density estimates: mathematical examples.
t=1.; z=6; g=.01; omega=1.; r=math.exp(-(g/omega)**2)
bulk=[]
for U in [12,16,64,256]:
    u=U-2*g*g/omega; a=u/2-z*t; d=(math.sqrt(u*u+16*r*r*t*t)-u)/4
    kinetic_upper=min(1.,2*(math.sqrt(z)*t-d)/u)
    pair_upper=1. if a<=0 else (2*z*t)**2/(a*a+(2*z*t)**2)
    bulk.append({'U_over_t':U,'u_over_t':u,'dimer_trial_binding_per_site':d,'ground_defect_density_upper':min(kinetic_upper,pair_upper),'kinetic_density_bound':kinetic_upper,'pair_density_bound':pair_upper})
gaperr=[{'volume':V,'gap_difference_upper':2*(1-r)*V*math.sqrt(z)*t} for V in [64,216,512]]
A0=.42; tau=.4; omega_p=11.538314
Fgauss=A0*A0*math.sqrt(math.pi)/(4*tau)*(1+2*(omega_p*tau)**2+math.exp(-(omega_p*tau)**2))
# SI example: NOT a material fit. Gaussian phase per bond and vacuum plane wave.
e=1.602176634e-19; hbar=1.054571817e-34; eps0=8.8541878128e-12; c=299792458.; hop_ev=.2; spacing=.4e-9
fluence=eps0*c*hbar*(hop_ev*e)/(e*e*spacing*spacing)*Fgauss
info={'environment':{'python':sys.version,'sympy':s.__version__,'numpy':np.__version__,'platform':platform.platform()},'local_pair_squared_norm':4,'filters':filters,'full_model_density_examples':bulk,'gap_error_examples':gaperr,'gaussian_example':{'A0':A0,'tau':tau,'omega':omega_p,'phase_field_integral':Fgauss,'illustrative_hopping_eV':hop_ev,'illustrative_bond_length_m':spacing,'vacuum_plane_wave_fluence_J_m2':fluence,'vacuum_plane_wave_fluence_mJ_cm2':fluence*.1},'all_assertions_passed':True}
(out/'r11_bulk_transport.json').write_text(json.dumps(info,indent=2)+'\n')
print(json.dumps(info,indent=2))
# Plot illustrative exact rational filter responses; no material measurements.
fig,ax=plt.subplots(figsize=(7,4.2)); et=np.logspace(-3,-.3,160)
for n in [2,3,4,5]:
    C=float(s.Rational(filters[n-2]['C'])); rr=2.**np.arange(n)
    y=C*et**(2*n-3)*64/(2*np.prod(64+(et[:,None]*rr[None,:])**2,axis=1))
    ax.loglog(et,y,label=f'{n} resolutions')
ax.set(xlabel=r'Abel resolution $\eta/t_h$',ylabel='Absolute residual from signed line at $U=8t_h$',title='High-order regular-DC filters: exact reference line');ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout();fig.savefig(out/'figure19_high_order_abel.png',dpi=180);plt.close(fig)
