#!/usr/bin/env python3
"""Independent Brillouin/Bessel one-dimensional Laplace checks of V146.

Tests are numerical diagnostics, not substitutes for the analytic proofs.
All reports explicitly describe number/precision of the assertions.
"""
from scipy.special import ive
from scipy.integrate import quad
import numpy as np
import math, json
from pathlib import Path

def Af(t):
    a=ive(0,2*t)
    return 2*(a-ive(1,2*t))*a*a

def Hf(t):
    a=ive(0,2*t)
    return 2*(a-ive(2,2*t))*a*a

def calc_chi(nu):
    u=nu*nu
    ib=quad(lambda t: math.exp(-u*t)*Af(t),0,np.inf,epsabs=2e-11,epsrel=2e-11)[0]
    J=quad(lambda t: math.exp(-u*t)*(1+u*t)*Hf(t),0,np.inf,epsabs=2e-11,epsrel=2e-11)[0]
    return .75*ib*J

ib0=quad(Af,0,np.inf,epsabs=2e-11,epsrel=2e-11)[0]
j0=quad(Hf,0,np.inf,epsabs=2e-11,epsrel=2e-11)[0]
q0=quad(lambda t:t*Af(t),0,np.inf,epsabs=2e-11,epsrel=2e-11)[0]
chi0=.75*ib0*j0
A=.75*q0*j0
B=(.75/(12*math.pi))*(2*ib0-j0)
checks=[]
def assert_check(label,truth):
    checks.append({'test':label,'pass':bool(truth)})
    if not truth: raise AssertionError(label)
assert_check('Ib zero = 1/3',abs(ib0-1/3)<2e-10)
assert_check('J0 strict lower than 2Ib0',j0<2*ib0)
assert_check('J0 strict greater than 1/3',j0>1/3)
assert_check('coefficients all positive',min(chi0,A,B)>0)
nu_weak=[.2,.1,.05,.025]
weak=[]
for nu in nu_weak:
    actual=calc_chi(nu)
    approx=chi0-A*nu**2-B*nu**3
    err=abs(actual-approx)
    weak.append(dict(nu=nu,exact_numeric=actual,three_term_asymptotic=approx,abs_error=err,scaled_remainder=err/nu**3))
    assert_check(f'positive chi nu={nu}',actual>0)
    assert_check(f'weak asymptotic residual/nu3 < 0.004, nu={nu}',err/nu**3<0.004)
assert_check('weak scaled remainder decreases on refinement',all(weak[i+1]['scaled_remainder']<weak[i]['scaled_remainder'] for i in range(len(weak)-1)))
nu_grid=[.025,.05,.1,.2,.3,.5,1,2,3,5,10,20]
vals=[calc_chi(nu) for nu in nu_grid]
for i in range(len(vals)-1):
    assert_check(f'monotonic between nu={nu_grid[i]} and {nu_grid[i+1]}',vals[i]>vals[i+1])
strong=[]
for nu in [10,20,40]:
    val=calc_chi(nu)
    leading=6/nu**4
    two=leading*(1-16/nu**2)
    strong.append(dict(nu=nu,exact_numeric=val,leading=leading,two_term=two,abs_error_two_term=abs(val-two)))
    assert_check(f'positive and below leading strong nu={nu}',0<val<leading)
assert_check('strong two-term scaled error decreases',strong[-1]['abs_error_two_term']/strong[-1]['leading']<strong[0]['abs_error_two_term']/strong[0]['leading'])
# Independent direct finite Brillouin grid check for one positive pinning.
N=72
x=(2*np.pi/N)*np.arange(N)
l=2*(1-np.cos(x)); h=4*np.sin(x)**2
u=1.0
sumB=sumJ=0.0
for i in range(N):
    for j in range(N):
        den=u+l+l[i]+l[j]
        sumB+=np.sum(l/den)
        sumJ+=np.sum(h/den+u*h/den**2)
chi_grid=.75*(sumB/N**3)*(sumJ/N**3)
chi_laplace=calc_chi(1)
assert_check('independent grid vs Laplace',abs(chi_grid-chi_laplace)<1e-7)
result={'test_count':len(checks),'passed':sum(1 for c in checks if c['pass']), 'all_pass':all(c['pass'] for c in checks), 'parameters':{'T':1,'Omega':1,'N_grid':N},'integrals':{'Ib0':ib0,'J0':j0,'Q0':q0},'weak_coefficients':{'chi0':chi0,'A':A,'B':B},'weak_tests':weak,'monotonic':dict(nu=nu_grid,chi=vals),'strong_tests':strong,'independent_grid':dict(nu=1,grid=chi_grid,laplace=chi_laplace,abs_diff=abs(chi_grid-chi_laplace)),'checks':checks}
Path('V146_VERIFICATION.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k not in ('checks','monotonic')},indent=2))
