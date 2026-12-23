#!/usr/bin/env python3
"""Independent algebraic/high-precision consistency checks for R02.

The tests certify equations of the specified analytical model, not a real
atomistic lattice, electron-phonon spectrum, or ambient-pressure device.
"""
import math, random, json
from pathlib import Path
import mpmath as mp
mp.mp.dps=55
mu_s=mp.mpf('.12')
d=1-mp.mpf('.62')*mu_s
L=mp.mpf('2.46')*(1+mp.mpf('3.8')*mu_s)
K_PER_MEV=(mp.mpf('0.001')*mp.mpf('1.602176634e-19')/(mp.mpf('1.380649e-23')*mp.mpf('1.2')))

def pairing(lam, omega):
    F=(1+(lam/L)**mp.mpf('1.5'))**(mp.mpf(1)/3)
    return omega*K_PER_MEV*F/mp.sqrt(1+lam)*mp.exp(-mp.mpf('1.04')*(1+lam)/(d*lam-mu_s))

root=mp.findroot(lambda x:pairing(x,mp.mpf(260))-300, (mp.mpf('2.3'),mp.mpf('2.8')))
limit=K_PER_MEV*mp.exp(-mp.mpf('1.04')/d)/mp.sqrt(L)
limitbare=300/limit

# Interval-free, high-precision numerical verification of displayed constants.
assert abs(float(root)-2.5412947872859175)<2e-13
assert abs(float(limitbare)-180.59052424390003)<1e-11

rng=random.Random(20261011)
max_dom_identity_error=0.0
max_analytic_gradient_error=0.0
count=0
for _ in range(1500):
    sigma=rng.uniform(.05,1.6)
    lamb=rng.uniform(.2,8.5)
    mu=rng.uniform(.001,.45)
    b=math.exp(-sigma*sigma/2)
    v=lamb/(1+lamb)
    u=v/b
    pdom1=u-1+u/(lamb+mu)
    pdom2=math.exp(sigma*sigma/2)*(1-mu/((1+lamb)*(lamb+mu)))-1
    err=abs(pdom1-pdom2)
    max_dom_identity_error=max(err,max_dom_identity_error)
    assert err<3e-14
    p0=rng.uniform(.1,2.8)
    d0=1-u+p0
    d1=1-u*b
    if min(d0,d1)>.02:
        k0=u/d0-mu
        k1=u*b/d1
        assert abs(k1-lamb)<2e-13
        assert ((k1>=k0)==(p0>=pdom2))
        modes=[1-u*math.exp(-sigma*sigma*j/2) for j in range(1,30)]
        assert min(modes)==modes[0]
        assert abs(modes[0]-d1)<1e-13
        count+=1

# Check derivative identity and inequality far beyond chosen witness.
for z in ('.15','.3','.8','1.0','2.6','3.5','10.0','100.0','10000.0'):
    x=mp.mpf(z)
    if x <=mu_s/d:continue
    step=mp.mpf('1e-14')*x
    numeric=(mp.log(pairing(x+step,mp.mpf(260)))-mp.log(pairing(x-step,mp.mpf(260))))/(2*step)
    y=(x/L)**mp.mpf('1.5')
    analytic=mp.mpf('1.04')*(1+mp.mpf('.38')*mu_s)/(d*x-mu_s)**2+(y-x)/(2*x*(1+y)*(1+x))
    e=float(abs(numeric-analytic))
    max_analytic_gradient_error=max(e,max_analytic_gradient_error)
    assert e<2e-22

report={'test_type':'independent high precision model algebra, not experimental material validation',
        'mp_dps':mp.mp.dps,
        'mp_lambda_req_at_260_mev':mp.nstr(root,54),
        'mp_asymptotic_omega_b_threshold_mev':mp.nstr(limitbare,54),
        'random_cases':1500,'physical_regime_dominance_checks':count,
        'max_pdom_algebra_absolute_error':max_dom_identity_error,
        'max_dlog_T_analytic_vs_numeric_error':max_analytic_gradient_error}
out=Path(__file__).resolve().parent.parent/'results'/'r02_property_tests.json'
out.write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
