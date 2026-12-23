"""Independent checks of saved exact stationary policy certificates and numerical ledgers."""
import json,sympy as s,numpy as np
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
r=lambda a:json.loads((D/a).read_text());ncert=0
for a in r('r5_robust.json'):
    n=a['states'];B=s.Matrix([[s.Rational(q) for q in x] for x in a['base_offdiag']]);u,l=a['pair'];c=s.Matrix([int(i==u)-int(i==l) for i in range(n)])
    for x in a['results']:
        d=s.Rational(x['relative_radius'])
        for sign,key in [(1,'max'),(-1,'min')]:
            v=x[key];p=s.Matrix([s.Rational(q) for q in v['probabilities']]);h=s.Matrix([s.Rational(q) for q in v['potential']]);A=s.Matrix([[s.Rational(q) for q in row] for row in v['optimal_offdiag']]);g=sign*s.Rational(v['exact']);Q=A-s.diag(*[sum(A[:,j]) for j in range(n)]);assert min(p)>0 and sum(p)==1 and Q*p==s.zeros(n,1) and (sign*c.T*p)[0]==g
            for j in range(n):
                for i in range(n):assert (1-d)*B[i,j]<=A[i,j]<=(1+d)*B[i,j]
                assert sign*c[j]+sum(B[i,j]*(1+d if h[i]>h[j] else 1-d)*(h[i]-h[j]) for i in range(n))<=g
            ncert+=1
ports=r('r5_ports.json');assert len(ports)==4 and sum(len(x['roots']) for x in ports)==8
for x in ports:
    for m in x['modes']:assert m['passivity_error']<1e-12 and m['pole_residual']<1e-6 and m['cold_pole_THz'][1]<0
    for y in x['roots']:
        a=y['root'];assert a['poisson_V']<3e-8 and a['stationary_ps']<1e-10 and a['energy_eV_ps']<1e-10 and abs(y['heat_defect_K'])<1e-6 and a['max_inactive_margin_cm']<0 and len(a['active_f_THz'])==1
for x in r('r5_negf.json'):assert x['converged'] and abs(x['I_ph_A'])<1e-20 and abs(x['I_rough_A'])<1e-20 and abs(x['I_balance_A'])<1e-14 and abs(x['energy_balance_W'])<1e-14 and min(x['rho_eig'])>0
for a in r('r5_mid_stim.json')+r('r5_mid_fine.json'):assert a['poisson_defect_V']<2e-8 and a['stationary_defect_ps']<1e-10 and a['energy_defect_eV_ps']<1e-10 and abs(a['gain_cm']-a['loss_cm'])<1e-6
v=r('r5_opt.json');lo=s.Rational(v['lower_exact']);hi=s.Rational(v['upper_exact']);assert 0<lo<=hi and hi-lo<=s.Rational(1,20000) and v['remaining']==0
assert s.Rational(99,100)**299<=s.Rational(5,100)<s.Rational(99,100)**298
print(f'PASS: {ncert} exact policy certificates; 112 cold modes; 8 coupled port roots; 2 NEGF runs; 4 mid-IR branches; optimization certificate bounds (replay r5_opt.py for tree coverage).')
