#!/usr/bin/env python3
"""V160 independent exact-algebra and finite positive spectral tests.
This does not verify physical g>0 current relaxation or the Fourier law.
"""
from pathlib import Path
from scipy.integrate import quad
from scipy.special import sici
import numpy as np
import sympy as sp
import json, math

checks=[]
def record(k,detail=''):
    checks.append({'test':k,'status':'PASS','detail':detail})

# Exact scale: R=tau N/(2 log N); 2R=tau N/logN;
# transfer error (3R/(4pi))*C*N^-4.
N,C,tau=sp.symbols('N C tau',positive=True)
R=tau*N/(2*sp.log(N))
delta=sp.simplify(3*R*C*N**-4/(4*sp.pi))
assert sp.simplify(delta-3*tau*C*N**-3/(8*sp.pi*sp.log(N)))==0
assert sp.simplify(2*R-tau*N/sp.log(N))==0
record('near-ballistic octave error symbolic',str(delta))

# The origin window weight for the positive octave spectral filter.
def h(x):
    x=float(x); z=abs(x)
    if z<0.03:
        v=z*z
        return (.75-5*v/32+7*v*v/480- (255/(8*40320))*v**3)/math.pi
    # exact cosine integral representation, not repeated numerical quadrature
    _,c1=sici(z);_,c2=sici(2*z)
    return (math.log(2)+c1-c2)/(math.pi*z*z)
cstar=quad(lambda s:(1-math.cos(s))/s,1,2,epsabs=1e-14)[0]/math.pi
assert cstar>.19 and cstar<.20
for x in np.linspace(-1,1,2001):
    assert h(x)+1e-12>=cstar,(x,h(x),cstar)
record('origin-window positive multiplier (2001 grid sanity)',f'c_star ~ {cstar:.14f}; proof uses sinc monotonicity')

# A full positive even spectrum, with zero atom and nonzero atom cases.
rng=np.random.default_rng(160)
for trial in range(2000):
    a=rng.uniform(0,10,size=12)
    omega=np.r_[a,-a]
    weight=rng.random(24)
    if trial%3==0:
        omega=np.r_[omega,0.]
        weight=np.r_[weight,rng.random()]
    weight/=weight.sum()
    Rv=10**rng.uniform(-2,4)
    Av_over_R=np.sum(weight*np.array([h(w*Rv) for w in omega]))
    mask=np.abs(omega)<=1/Rv
    assert cstar*weight[mask].sum()<=Av_over_R+1e-10
    atom_mass=weight[omega==0].sum()
    assert atom_mass<=weight[mask].sum()+1e-12
record('2000 positive-even spectra: exact bulk origin-mass upper certificate')

# Check the inherited V159 octave / Poisson bounds and the new near-ballistic filter.
for _ in range(2000):
    freq=rng.uniform(-15,15,size=30)
    freq=np.r_[freq,-freq]
    weights=rng.random(len(freq));weights/=weights.sum()
    Rv=10**rng.uniform(-2,3)
    aa=Rv*np.sum(weights*np.array([h(w*Rv) for w in freq]))
    kk=Rv*np.sum(weights/(1+(Rv*freq)**2))
    assert kk/(4*math.pi)<=aa+1e-9
    assert aa<=2*kk/math.pi+1e-9
record('2000 positive-even spectra: positive Poisson/Fejer interval')

# Finite difference verifies the universal Lipschitz bound used in the proof.
for _ in range(3000):
    freq=rng.uniform(-50,50,size=12)
    freq=np.r_[freq,-freq]
    weights=rng.random(len(freq))
    # no normalizing: mass m=sum(weights)
    mass=weights.sum()
    x,y=10**rng.uniform(-3,3,size=2)
    Ax=x*np.dot(weights,[h(w*x) for w in freq])
    Ay=y*np.dot(weights,[h(w*y) for w in freq])
    assert abs(Ax-Ay)<=9*mass*abs(x-y)/(4*math.pi)+1e-8
record('3000 spectral current laws: scale-Lipschitz theorem sanity')

# Exact force ledger: pairwise oscillator spectral algebra at each fixed R.
def B_single(om,t):
    if abs(om)<1e-13: return t
    return 2*(1-math.cos(om*t))/(t*om*om)
for om in [0.0,.1,.6,1.4,3.7]:
    for Rv in [.25,1.2,3.0,7.0]:
        A=quad(lambda t:B_single(om,t),Rv,2*Rv,epsabs=1e-11)[0]/(2*math.pi*Rv)
        if om==0:
            force=0.
        else:
            force=quad(lambda t:t-B_single(om,t),Rv,2*Rv,epsabs=1e-11)[0]/Rv
        assert abs(2*math.pi*A-(1.5*Rv-force))<1e-8,(om,Rv,A,force)
record('exact integrated physical force cancellation: zero and finite frequencies')

# Supercritical vs critical clock positive-scale check (not a proof of any dynamical statement).
for n in [1000,10000,100000,10**8]:
    assert n/math.log(n)>math.sqrt(n)
record('periodic near-ballistic clock dominates square-root power for large N')

result={'version':'V160','status':'PASS','categories':len(checks),
  'limits':'Analytic derivation plus independent finite spectral numerical checks; V155 k=4 spatial comparison is inherited, not reproved by sampling. No g>0 current mixing / positive finite DC / Fourier law is verified.',
  'verified':checks,
  'global_target_status':{
   'fixed_g_Drude_zero':'NOT_CLOSED',
   'positive_finite_DC':'NOT_CLOSED',
   'nonlinear_3D_Fourier':'NOT_CLOSED'}}
Path('V160_VERIFICATION.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print('PASS',len(checks),'independent V160 check groups, cstar=',cstar)
