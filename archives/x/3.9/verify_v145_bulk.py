#!/usr/bin/env python3
"""Numerical regression for V145 Brillouin-zone limit and its explicit finite-box envelope."""
import numpy as np,json
from pathlib import Path
p=Path(__file__).resolve().parent
cases=json.loads((p/'V145_VERIFICATION.json').read_text())['exact_harmonic_cases']
nk=128
c=np.cos(2*np.pi*np.arange(nk)/nk)
cx=c[:,None,None];cy=c[None,:,None];cz=c[None,None,:]
report=[]
for ratio in (0.2,1.0,12.,100.):
    T=Omega=1.;nu2=ratio;a=nu2+6*Omega**2;vartheta=6*Omega**2/a
    d=nu2+2*Omega**2*(3-cx-cy-cz)
    b=float(np.mean(2*(1-cx)/d))
    i1=float(np.mean(4*(1-cx**2)/d))
    i2=float(np.mean(4*(1-cx**2)/d**2))
    chi=3*T**3*Omega**2/4*b*(i1+nu2*i2)
    assert chi>0
    for x in cases:
        if x['nu2_over_Omega2']!=ratio:continue
        N=x['N'];m=N-2
        bound=18*T**3*Omega**2/nu2**2*vartheta**(N-1)
        bound+=12*T**3*Omega**2/nu2**2*vartheta**m
        bound+=12*T**3*Omega**2/a**2*vartheta**m*((m+1)/(1-vartheta)+vartheta/(1-vartheta)**2)
        actual=abs(x['Mprime']-chi)
        # tiny allowance for BZ quadrature numerical error
        assert actual<=bound+2e-9,(ratio,N,x['graph'],actual,bound)
        report.append(dict(N=N,graph=x['graph'],ratio=ratio,
                           BZ_approx=chi,finite_derivative=x['Mprime'],
                           observed_error=actual,provable_error_envelope=bound))
(p/'V145_BULK_VERIFICATION.json').write_text(json.dumps(dict(cases=report,nk=nk,
        note='BZ discretization is only numerical; source analytic walk estimate proves infinite-lattice limit.'),indent=2)+'\n')
print(f'V145 bulk comparison PASS: {len(report)} finite graph cases; BZ grid {nk}^3.')
print('nu^2=Omega^2=T=1 BZ chi =',[a['BZ_approx'] for a in report if a['N']==3 and a['ratio']==1.][0])
