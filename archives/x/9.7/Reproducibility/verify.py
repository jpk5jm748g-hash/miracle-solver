#!/usr/bin/env python3
"""Numerical cross-checks for R40. Finite tests do not substitute for theorems."""
import json, math
from pathlib import Path
import numpy as np
from scipy.special import jn_zeros, jv, expit
from scipy.integrate import quad
from scipy.optimize import brentq

PASSED=[]
def check(condition,name):
    assert bool(condition),name
    PASSED.append(name)

a=1.; gamma=.45; alpha=math.pi/3; R1_over_a=3.
roots=jn_zeros(1,150)
j1,j2=roots[:2]
beta=alpha*(R1_over_a**2/2)*(j2*j2-j1*j1)
check(j2>j1>0,'Bessel j11 j12 order')
check(abs(beta-162.74935453762265)<1e-10,'closed-form dimensionless Bessel gap')

def b(r):
    if r<=.9: return 1.
    if r>=.99:return 0.
    v=(r-.9)/.09
    return float(expit(-1/(1-v)+1/v))
def W(r):return math.exp(-r*r/2)*b(r)
norm=quad(lambda r:r*jv(1,j1*r)**2,0,1,epsabs=1e-13)[0]
def split(fn):
    return sum(quad(fn,x,y,epsabs=2e-13,epsrel=3e-12,limit=300)[0] for x,y in ((0,.9),(.9,.99),(.99,1)))
m1=split(lambda r:r*jv(1,j1*r)**2*W(r))/norm
m2=split(lambda r:r*jv(1,j1*r)**2*W(r)**2)/norm
v=m2-m1*m1
check(abs(m1-.8488229384940957)<3e-12,'independent R39 radial first moment')
check(abs(m2-.7274205213476514)<3e-12,'independent R39 radial second moment')
check(v>0,'radial Parseval variance positive')
# Truncated explicit normalized Dirichlet-Bessel coefficients (not a completeness proof).
B2=jv(2,roots)
c0=abs(B2[0])
coefs=[]
for k,rk in enumerate(roots):
    val=2*split(lambda r:r*jv(1,j1*r)*jv(1,rk*r)*W(r))/(c0*abs(B2[k]))
    coefs.append(val)
check(abs(coefs[0]-m1)<3e-12,'Bessel ground overlap equals first moment')
res=sum(c*c for c in coefs[1:])
check(0 <= res <= v+3e-10,'finite Bessel Parseval sum does not exceed radial variance')
check(abs(res-v)<3e-10,'150-radial-mode independent Parseval convergence')

def eval_chiderivs(s):
    if abs(s)>=1:return 0,0,0
    B=1-s*s
    f=1-1/B-s*s/(2*gamma*gamma)
    d1=-2*s/B**2-s/gamma**2
    d2=-2/B**2-8*s*s/B**3-1/gamma**2
    d3=-24*s/B**3-48*s**3/B**4
    z=math.exp(f)
    return z*d1,z*(d1*d1+d2),z*(d1**3+3*d1*d2+d3)
C0=2*quad(lambda s: abs(eval_chiderivs(s)[0]),0,1,epsabs=1e-12)[0]
C1=2*quad(lambda s: abs(eval_chiderivs(s)[1]),0,1,epsabs=1e-12,limit=400,points=[.1,.3,.5,.7,.85,.9,.95])[0]
z3=brentq(lambda s: eval_chiderivs(s)[2],.80,.87,xtol=1e-14)
C2=2*(quad(lambda s: eval_chiderivs(s)[2],0,z3,epsabs=1e-13)[0]-quad(lambda s: eval_chiderivs(s)[2],z3,1,epsabs=1e-13)[0])
check(abs(C0-2)<1e-10,'exact pulse total-variation numeric check')
check(abs(C2-33.291147115713676)<1e-8,'compact Gaussian third derivative integral')
check(C2/beta**2 < C1/beta < C0,'positive radial gap yields stronger frequency bound')
D=min(C0,C1/beta,C2/beta**2)
q=.01
first=q*math.sqrt(v/2)*D
rem=math.expm1(2*q)-2*q
upper=(first+rem)**2
check(upper<4.084e-8,'illustrative all-orders global full-space leakage upper')
check(upper>rem*rem,'global bound dominates generic Dyson remainder')
# The witness |+0> is sent to Bell by the ideal CNOT; product overlap <= 1/sqrt(2).
Bell=np.array([1,0,0,1],dtype=complex)/math.sqrt(2)
rng=np.random.default_rng(20261013)
for k in range(20):
    aa=rng.normal(size=2)+1j*rng.normal(size=2)
    bb=rng.normal(size=2)+1j*rng.normal(size=2)
    aa/=np.linalg.norm(aa);bb/=np.linalg.norm(bb)
    overlap=abs(np.vdot(Bell,np.kron(aa,bb)))
    check(overlap<=1/math.sqrt(2)+1e-13,f'Schmidt overlap trial {k}')
# attainment of the maximal product overlap
check(abs(abs(np.vdot(Bell,np.kron(np.array([1.,0]),np.array([1.,0]))))-1/math.sqrt(2))<1e-15,
      'Bell Schmidt product overlap saturation')
floor=math.sqrt(2-math.sqrt(2))
check(abs(floor-.7653668647301795)<1e-12,'CNOT lower operator-norm bound')
result={'test_count':len(PASSED),'tests':PASSED,
        'j_1_1':float(j1),'j_1_2':float(j2), 'alpha':alpha, 'R1_over_a':R1_over_a,
        'beta':float(beta), 'm1':m1,'m2':m2,'vW':v,
        'bessel_150_mode_variance_sum':res,'bessel_150_tail_abs':v-res,
        'chi_derivative_L1':{'C0':C0,'C1':C1,'C2':C2},
        'numeric_D_using_N0to2':D,'q':q,'first_order_norm_upper':first,
        'higher_orders_norm_upper':rem,'global_probability_upper':upper,
        'CNOT_operator_norm_floor':floor,
        'caution':'Finite numerical verification only; theorem proves symbolic bounds for reference Hamiltonian, not physical materials.'}
Path('verification_02.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
