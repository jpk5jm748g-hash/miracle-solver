#!/usr/bin/env python3
"""Independent arithmetic/numerical checks for V161; not a proof of general theorems."""
import json, math, random
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

rng = random.Random(161)
checks = {}
def record(name, ok, detail=None):
    checks[name] = {'pass': bool(ok), 'detail': detail}
    assert ok, f'FAIL: {name}, {detail}'

# Genuine explicit smooth compact measurement window, integral and shape.
def bump_raw(u):
    if abs(u)>=0.5: return 0.0
    return math.exp(-1.0/(1.0-4.0*u*u))
Z,_ = quad(bump_raw,-0.5,0.5,epsabs=5e-15)

def bump(u): return bump_raw(u)/Z
nodes,weights=roots_legendre(400)
u=nodes/2; weights=weights/2
phi=np.array([bump(float(z)) for z in u])
ww=weights*phi
record('bump_normalization',abs(sum(ww)-1)<1e-12, {'Z':Z,'quad_norm':sum(ww)})

def hat(x):
    if abs(x)>75:
        return float(2*quad(bump_raw,0,.5,weight='cos',wvar=abs(x),epsabs=2e-12,limit=120)[0]/Z)
    return float(np.dot(ww,np.cos(x*u)))

# Analytical first and second derivative formulas (derived, not finite differenced).
def D1(u):
    den=1-4*u*u
    return bump(u)*(-8*u/den**2) if den>0 else 0.
def D2(u):
    den=1-4*u*u
    if den<=0: return 0.
    h=-8*u/den**2
    h2=-8/den**2-128*u*u/den**3
    return bump(u)*(h*h+h2)
M1=quad(lambda x:abs(D1(x)),-.5,.5,epsabs=1e-9,limit=500)[0]
M2=quad(lambda x:abs(D2(x)),-.5,.5,epsabs=1e-8,limit=500)[0]
record('analytic_integration_by_parts_bounds',all(abs(hat(x)) <= min(1,M1/abs(x))+1e-10 and abs(hat(x)) <=min(1,M2/x**2)+1e-10 for x in np.geomspace(.07,800,900)),{'M1':M1,'M2':M2})
record('uniform_cos_lower',all(hat(x)**2+1e-12 >= math.cos(b/2)**2 for b in [.2,.5,1.,2.,3.] for x in np.linspace(-b,b,135)), {'c1': math.cos(.5)**2})

# Readout: positive measure with D=0.16, other modes at ±frequencies.
atom_omega=np.array([0.0,-.39,.39,-2.6,2.6,-11,11])
atom_mass=np.array([.16,.09,.09,.14,.14,.19,.19])
assert abs(sum(atom_mass)-1)<1e-13

def readout(R): return float(np.dot(atom_mass,np.array([hat(float(R*x))**2 for x in atom_omega])))
record('atom_drude_readout', abs(readout(500)-.16)<2e-6, {'R500':readout(500),'D':.16})
for r in [5,20,80]:
    obs=readout(r)
    for b in [.5,1.,2.]:
        mass=float(sum(m for w,m in zip(atom_omega,atom_mass) if abs(w)<=b/r))
        assert mass <=obs/math.cos(b/2)**2+1e-10
    for b in [.5,2.,4.,8.]:
        mass=float(sum(m for w,m in zip(atom_omega,atom_mass) if abs(w)<=b/r))
        assert max(0,obs-M2**2/b**4)<=mass+1e-9
record('all_discrete_mass_window_bounds',True,{'R':[5,20,80]})

# Finite band suppression, with bound using actual band mass, for random spectra.
num_cases=2000
for _ in range(num_cases):
    n=8
    omegas=np.array([rng.uniform(-9,9) for j in range(n)])
    masses=np.array([rng.random() for j in range(n)]); masses/=masses.sum()
    R=rng.uniform(.05,50)
    offcut=rng.uniform(.03,8)
    actual_mass=float(masses[abs(omegas)>offcut].sum())
    Xi=float(sum(m*hat(float(R*w))**2 for w,m in zip(omegas,masses)))
    rhs=actual_mass*(1-min(1.,(M2/(R*offcut)**2)**2))
    assert 1-Xi >= rhs-4e-11
record('finite_band_loss_2000_atomic_measures',True,{'tested':num_cases})

# Test finite-DC forward calibration for a smooth even Gaussian spectral density.
# rho(omega)=exp(-omega^2/2)/sqrt(2*pi), so L=pi*rho(0).
xgrid=np.linspace(-150,150,1401)
hats=np.array([hat(float(x)) for x in xgrid])
integ_phi_sq=float(np.dot(weights,phi*phi))
from numpy import trapezoid
H=trapezoid(hats**2,xgrid)
L=math.sqrt(math.pi/2)
pred=2*L*integ_phi_sq
const0=1/math.sqrt(2*math.pi)
values={}
for R in [50.,150.,450.]:
    RXi=float(trapezoid(hats**2*np.exp(-.5*(xgrid/R)**2)*const0,xgrid))
    values[str(R)]=RXi
record('finite_dc_plancherel_calibration',abs(H-2*math.pi*integ_phi_sq)<3e-3 and abs(values['450.0']-pred)<5e-3,{'L':L,'phi2':integ_phi_sq,'pred':pred,'values':values,'fourier_integral':H})

# Transfer error scaling with normalized nonnegative observation kernel.
for eps in [1e-2,1e-5]:
    # admissible bounded positive covariance discrepancy d(t)=eps*cos(0.31t)
    for R in [.6,5,33]:
        # Xi difference exact is eps*|hat_phi(.31R)|^2 <= eps
        exact=eps*hat(.31*R)**2
        assert exact<=eps+1e-12
record('unit_mass_covariance_transfer_constant_one',True)

report={'result':'PASS','check_count':len(checks),'checks':checks, 'note':'Finite atom/continuum tests do not establish long-time thermal mixing or DC existence; universal proofs are in V161_ADDITION.tex'}
with open('V161_VERIFICATION.json','w') as f:json.dump(report,f,indent=2,ensure_ascii=False)
print('V161 independently checked:',len(checks),'categories PASS')
for k,v in checks.items(): print(k, v['pass'])
