#!/usr/bin/env python3
"""Independent V157 scale and positive-kernel tests; no nonlinear mixing claim."""
import json, math
import numpy as np
from pathlib import Path
import sympy as sp

N,L,w,ep = sp.symbols('N L w ep',positive=True)
R=sp.sqrt(N/L)/w
u=w*sp.sqrt(N/L)
checks=[]
def exact(label,expression):
    residual=sp.simplify(expression)
    if residual!=0: raise AssertionError((label,residual))
    checks.append({'check':label,'status':'PASS'})
exact('V156 time identity',R-N/(L*u))
exact('Fejer boundary leading term', R/u-w**(-2))
exact('Fejer boundary second term',R*L**sp.Rational(3,2)/N-L/(sp.sqrt(N)*w))
exact('critical window',R.subs(w,L**ep)-sp.sqrt(N)/L**(sp.Rational(1,2)+ep))
exact('critical log leading rate',(R/u).subs(w,L**ep)-L**(-2*ep))
exact('frequency resolution',(1/R).subs(w,L**ep)-N**(-sp.Rational(1,2))*L**(sp.Rational(1,2)+ep))

# Spectral multipliers and the pointwise inequality from the analytic proof.
xx=np.concatenate([np.array([0.]), np.logspace(-9,6,100000),-np.logspace(-9,6,100000)])
sinc=np.sinc(xx/(2*np.pi))
ineq=((1+xx**2)*sinc**2 <= 5+3e-12)
assert np.all(ineq)
checks.append({'check':'pointwise Fejer-Poisson multiplier inequality on ± 100000 log points','status':'PASS',
               'max_LHS':float(np.max((1+xx**2)*sinc**2))})

# Gaussian two-sided finite-atomic examples: direct time/spectral/Abel formula.
rng=np.random.default_rng(20261101)
maximum=0
for case in range(500):
    omegas=rng.uniform(-10,10,size=24)
    masses=rng.random(24)
    masses/=sum(masses)
    Rv=10**rng.uniform(-2,4)
    z=omegas*Rv
    F=Rv/(2*np.pi)*np.sum(masses*np.sinc(z/(2*np.pi))**2)
    K=Rv*np.sum(masses/(1+z*z))
    assert F >= -1e-14 and F <= 5/(2*np.pi)*K+1e-12
    # Time-domain triangle integral computed analytically per atomic frequency.
    numer=np.where(np.abs(z)<1e-5,1-z*z/12+z**4/360,
                   2*(1-np.cos(z))/z**2)
    FT=Rv/(2*np.pi)*np.sum(masses*numer)
    err=abs(F-FT)
    maximum=max(maximum,err)
    assert err < 3e-6  # cancellation only for small frequencies
checks.append({'check':'500 independent positive atomic spectra: Fejer time/spectral & Abel inequality',
               'status':'PASS','max_time_spectral_error':maximum})

# Positive Drude sample with a zero-frequency atom: readout -> mass.
rho0=0.17
omega=np.array([0,1,-1,3,-3],dtype=float)
m=np.array([rho0,.2,.2,.215,.215])
for testR in [100,1000,10000,100000]:
    drude=float(np.dot(m,np.sinc(omega*testR/(2*np.pi))**2))
    assert abs(drude-rho0) <= 2.0/testR**2
checks.append({'check':'positive Drude atom normalization and 1/R^2 off-origin leakage','status':'PASS'})

out={'version':'V157','scope':'Exact algebra, spectral kernels, positive atomic examples, not genuine g>0 mixing',
     'total_tests':len(checks),'checks':checks,
     'unproved':['Boundedness of actual quartic long-time Fejer diagonal',
                 'Convergence to a strictly positive finite DC value',
                 'Nonstationary N^2 Fourier law']}
Path('V157_VERIFICATION.json').write_text(json.dumps(out,indent=2)+'\n')
print('V157 checks PASS',len(checks),'max time spectral rounding', maximum)
