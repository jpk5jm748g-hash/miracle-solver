"""Independent checks of archived R6 certificates and numerical diagnostics.
Exact algebra verifies the stored rational matrices and affine thermal surrogate,
not the continuum physical model. Full numerical runs use the corresponding r6 scripts.
"""
import json
from pathlib import Path
from fractions import Fraction as F
import sympy as sp
D=Path(__file__).resolve().parent.parent/'data'
load=lambda n:json.loads((D/(n+'.json')).read_text())
# Independent exact Sylvester verification (not the generating LDL factorization).
num=0
for r in load('r6_stability'):
    if not r['within_thermal_range']: continue
    A=sp.Matrix([[sp.Rational(x) for x in row] for row in r['A_exact']]); P=sp.Matrix([[sp.Rational(x) for x in row] for row in r['P_exact']]); B=-(A.T*P+P*A)
    for M in (P,B):
        assert M==M.T and all(M[:i,:i].det()>0 for i in range(1,6))
    assert all(sp.Rational(x)>0 for x in r['equilibrium_p_exact']) and sum(sp.Rational(x) for x in r['equilibrium_p_exact'])==1
    assert sp.Rational(r['equilibrium_s_exact'])>0 and F(r['R_area_exact'])>0
    num+=1
assert num==4
# Verify roots and exact ratios directly with the rounded node data.
mid=load('r6_midthermal'); assert len(mid)==18
for r in mid:
    assert r['poisson_defect_V']<2e-8 and r['stationary_defect_ps']<1e-12 and r['energy_defect_eV_ps']<1e-12
    assert abs(r['WPE']-r['Pout_area_Wm2']/r['Pin_area_Wm2'])<1e-13
for cert in load('r6_thermal_cert'):
    lo,hi=cert['T_interval']; ns=cert['ns']; rs=sorted([r for r in mid if r['ns_m2']==ns and lo<=r['T_K']<=hi],key=lambda r:r['T_K']); ts=[F(r['T_K']) for r in rs]; pin=[F(str(r['Pin_area_Wm2'])) for r in rs]; pout=[F(str(r['Pout_area_Wm2'])) for r in rs]; H=[a-b for a,b in zip(pin,pout)]; assert all(h>0 for h in H) and all(b<a for a,b in zip([y/x for x,y in zip(pin,pout)],[y/x for x,y in zip(pin[1:],pout[1:])]))
    for s in cert['sinks']:
        assert F(s['R_max_exact'])==(ts[-1]-F(s['T_sink_K']))/H[-1]
    op=cert['improved_robust_optimum']; sink=F(op['sink_min_exact']); assert sink==250
    for key,res in [('best',F(2,10**8)),('worst',F(5,10**8))]:
        x=F(op[key]['T_exact']); i=next(i for i in range(len(ts)-1) if ts[i]<=x<=ts[i+1]); a=(x-ts[i])/(ts[i+1]-ts[i]); pp=pin[i]+a*(pin[i+1]-pin[i]); po=pout[i]+a*(pout[i+1]-pout[i]); assert x==sink+res*(pp-po); assert po/pp==F(op[key]['eta_exact']); assert 0<po/pp<1
    assert F(op['worst']['eta_exact'])<F(op['best']['eta_exact'])
    assert cert['original_sink_interval'][0]>cert['original_sink_interval'][1]
res=load('r6_response'); assert len(res)==3
for x in res:
    r=x['stationary']; assert r['defect']<2e-12 and abs(r['I_balance_A'])<2e-18 and abs(r['energy_defect_W'])<1e-18 and r['rho_min']>0
    for v in x['response']:
        assert v['converged'] and v['spectral_defect_per_eV2']<1e-9 and v['linearized_Dyson_trace_defect']<1e-10
        if v['vertex']:
            if v['photon_eV']>0: assert v['chi_per_eV'][1]<0
            else: assert v['dI_balance_A_per_eV']<1e-15
    assert x['finite_difference'][-1]['chi_relative_error']<1e-6
m=load('r6_maxwell'); assert len(m)==27 and max(r['power_balance_rel'] for r in m)<1e-13 and all(r['alpha_exact_top_bottom_cm']>0 for r in m)
c=load('r6_coulomb'); assert c['exact_invariant_matrix_residual']==0 and c['integration_invariant_defect']<1e-11 and c['entropy_identity_error']<1e-12 and all(b>=a for a,b in zip(c['entropy'],c['entropy'][1:])); assert 0<c['occupancy_range'][0]<c['occupancy_range'][1]<1
b=load('r6_bounds'); assert all(r['internal_optical_fraction']<=r['activity_WPE_upper']+1e-12<=r['quadratic_upper']+1e-12 and r['entropy_kB_ps']+1e-12>=r['logsum_entropy_lower_kB_ps'] and r['entropy_balance_defect']<1e-10 for r in b['kinetic']); assert all(0<r['ratio']<1 and r['integral_error']<1e-10 for r in b['gaussian']); assert all(r['device_zero_failure_tests']==299 for r in b['reliability'])
print('PASS: 4 exact Lyapunov matrix certificates; 2 exact affine thermal certificates (4 endpoint roots); 18 mid-IR nodes; 3 NEGF projections; 27 planar Maxwell cases; collision and activity diagnostics.')
print('Scope: exact rational checks concern stored reduced models; numeric residual checks do not certify the continuum.')
