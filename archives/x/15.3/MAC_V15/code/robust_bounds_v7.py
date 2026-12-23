"""Arithmetic and independent finite-model checks for V7 theorems.
No physical control calibration. Rate thresholds are necessary in a common-state
competition model, not predictions for the geminate cage reaction.
"""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from pathlib import Path
import json, math, random
OUT=Path(__file__).resolve().parents[1]/'results'/'robust_bounds_v7.json'
with localcontext() as ctx:
    ctx.prec=60
    R=D('8.31446261815324'); T=D('341.15'); kB=D('1.380649e-23'); h=D('6.62607015e-34')
    Tref=D('313.15'); barrier=D('8.8')*D('4184')
    k_eyring=kB*Tref/h*(-barrier/(R*Tref)).exp()
    targets=[F(99,100),F(999,1000),F(9999,10000),F(999999,1000000)]
    rates={'hexane':830000,'methanol':420000,'acetonitrile':140000,'acetonitrile_alternate':190000}
    rows=[]
    for s in targets:
        odds=s/(1-s); ratio=D(odds.numerator)/D(odds.denominator)
        S=D(s.numerator)/D(s.denominator)
        n=int((D('0.05').ln()/S.ln()).to_integral_value(rounding='ROUND_CEILING'))
        rows.append({'target':str(s),'odds':str(odds),'min_k_desired_per_s':{k:str(odds*v) for k,v in rates.items()},'barrier_advantage_at_341K_kJ_mol':str(R*T*ratio.ln()/1000),'zero_failure_iid_trials_95pct':n})
    # Static electron spin energy range for two electrons, g=2, not orbital effects.
    muB=D('9.2740100657e-24'); NA=D('6.02214076e23'); B=D('0.9')
    electron_spin_range=4*muB*B*NA/1000
    values={'ISC_central_model':{'phi_ISC_range':['0.40','0.69'],'k_ISC_lower_s_inv':str(D('0.40')/D('5.6e-9')),'k_ISC_upper_s_inv':str(D('0.69')/D('5.6e-9')),'k_S_fragment_s_inv':str(D('0.31')/D('5.6e-9')),'k_T_fragment_lower_s_inv':str(D('0.40')/D('0.69')/D('0.11e-9')),'k_T_fragment_upper_s_inv':str(1/D('0.11e-9'))},'rows':rows,'DMF_literature_G_kJ_mol':str(barrier/1000),'DMF_Eyring_k_s_inv_kappa1':str(k_eyring),'two_electron_Zeeman_spectral_range_at_0p9T_kJ_mol':str(electron_spin_range)}
# Exact algebra check: constant rate cage with arbitrary positive rates and eventual absorption.
# States: cage C, free F; C->D,cage loss, escape; F->C or irreversible loss.
# Verify q_C and q_F satisfy exact absorption equations for 1000 deterministic samples.
rng=random.Random(1729)
for _ in range(1000):
    d,c,e,a,l=map(F,[rng.randint(1,100) for j in range(5)])
    q=d/(d+c+e*l/(a+l)); qf=a*q/(a+l)
    assert q*(d+c+e)==d+e*qf
    assert qf*(a+l)==a*q
    assert (1-q)/q==c/d+e/d*l/(a+l)
values['exact_constant_cage_identity_tests']=1000
# Exact finite-time identity by rational forward-Euler Markov chain with arbitrary controls.
# This is a discrete algebra stress test, not a numerical continuum certificate.
# Chosen ratio lower bounds: c>=d/8, e>=d/4, a<=3*l.
steps=100; cases=100; worst=F(0)
for j in range(cases):
    C,Fpop,Y,Lc,Lf=map(F,[1,0,0,0,0]); dt=F(1,1000)
    for i in range(steps):
        d=F(rng.randint(1,8)); c=d/8+F(rng.randint(0,8),8); e=d/4+F(rng.randint(0,8),4)
        l=F(rng.randint(1,8)); a=l*F(rng.randint(0,3));
        Dflux=d*C*dt; Lcflux=c*C*dt; Eflux=e*C*dt; Aflux=a*Fpop*dt; Lfflux=l*Fpop*dt
        C+=-Dflux-Lcflux-Eflux+Aflux; Fpop+=Eflux-Aflux-Lfflux
        Y+=Dflux;Lc+=Lcflux;Lf+=Lfflux
        assert C>=0 and Fpop>=0 and C+Fpop+Y+Lc+Lf==1
        assert Fpop+Lf>=Y/16 and Lc>=Y/8
        assert Y<=F(16,19)*(1-C)
    worst=max(worst,Y)
values['exact_discrete_stress_test']={'cases':cases,'steps_per_case':steps,'max_target_fraction_float':float(worst),'model':'synthetic rational discrete Markov flux, not physical or continuum simulation'}
OUT.write_text(json.dumps(values,indent=2)+'\n')
print(json.dumps(values,indent=2))
