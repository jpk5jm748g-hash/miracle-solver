#!/usr/bin/env python3
"""Independent numerical checks for V171's exact kernel, scaling, and a compact-band positive-spectrum calibrator.
These checks DO NOT prove the actual positive-g quartic DC or its spectral density.
"""
from math import log, cos, sin, pi, sqrt, atan
from scipy.integrate import quad
from scipy.special import sici
from pathlib import Path
import numpy as np
import json

def w(x):
    x=abs(float(x))
    if x<1e-6:
        return 1.5-5*x*x/16 # expansion to first correction for tiny x; not used for accuracy check
    _,ci1=sici(x)
    _,ci2=sici(2*x)
    return 2*(log(2)-(ci2-ci1))/x**2

def v(x):
    x=abs(float(x))
    if x<1e-6:return 1.5
    I=x*x*w(x)/4
    return (2*(cos(x)-cos(2*x))-4*I)/x**2

checks=0; errors={}
# analytic w identity against direct-time quadrature
for x in np.geomspace(.01,80,70):
    ww=quad(lambda s: s*(sin(x*s/2)/(x*s/2))**2,1,2,epsabs=5e-12)[0]
    diff=abs(w(x)-ww)
    assert diff<1e-8,(x,diff)
    errors['w_formula']=max(errors.get('w_formula',0),diff);checks+=1
# kernel v=d/dx[xw] at interior points
for x in np.geomspace(.07,60,65):
    dx=max(1e-5,x*5e-5)
    num=((x+dx)*w(x+dx)-(x-dx)*w(x-dx))/(2*dx)
    diff=abs(v(x)-num)
    assert diff<6e-6,(x,diff)
    errors['v_derivative']=max(errors.get('v_derivative',0),diff);checks+=1
# exact finite interval integral v = xw(x) boundary, and w full integral 2pi
for R in [5,15,50,100]:
    vp=quad(v,0,R,epsabs=1e-9,limit=400)[0]
    assert abs(vp-R*w(R))<1e-7,(R,vp,R*w(R))
    wp=quad(w,0,R,epsabs=1e-9,limit=400)[0]
    assert 0<pi-wp<8*log(2)/R,(R,wp)
    checks+=2
# exact DC of a separate finite-band constant density spectral control
A=.7;omega=.5
for eta in [.8,.1,.01,.001]:
    K=2*A*atan(omega/eta)
    assert 0<K<pi*A and K>pi*A-2*A*eta/omega
    checks+=1
# Physical transfer envelope k^-2 log k is summable; compare explicit tail integral.
def tail_log(n): return (log(n)+1)/n
for n in [10,30,100,1000]:
    terms=sum(log(k)/k**2 for k in range(n,15*n))
    assert terms<tail_log(n-1)
    checks+=1

out={
 'version':'V171','date_kst':'2026-11-06',
 'tests':checks, 'largest_numerical_residuals':errors,
 'spectral_counterexample':'Analytically proved in V171 TeX; finite precision checks are not proof of nonsummable infinite variation.',
 'physical_interface':'Uses exact inherited V155/V156 covariance transfer; no independent recomputation of entire V154 dynamical estimate.',
 'true_fixed_g_dc':'NOT CLOSED',
 'N2_nonlinear_Fourier':'NOT CLOSED',
 'result':'PASS auxiliary kernel and transfer-rate consistency checks only'
}
Path(__file__).with_name('V171_VERIFICATION.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(out,indent=2))
