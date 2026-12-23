#!/usr/bin/env python3
"""R41 independent deterministic quadrature (not a physical measurement).
All lengths measured in units of minor radius a; vacuum Coulomb strength in k_e e^2/a.
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
from scipy.special import j1, jn_zeros
from numpy.polynomial.legendre import leggauss

J11=float(jn_zeros(1,1)[0]); R=20.0; s=1.0; delta=.01
D=(R+1)/(R-1)**3 - 1/R**2
err=[R**2*D, 4*s*s*R*R/(R-1-s)**4,
     delta*R*R/(s*(R-1-s-delta)**2)]
eps=sum(err)
lower=(2*s/R**2)*(.5-eps)
assert eps<.5 and lower>0
assert np.isclose(lower,0.0012386534705117309,rtol=1e-12)


def integrate(nr:int,nphi:int,ntheta:int,gaussian:bool=False):
    lr,wr=leggauss(nr)
    lr=(lr+1)/2; wr=wr/2
    lp,wp=leggauss(nphi)
    lp=(lp+1)*math.pi; wp=wp*math.pi
    lt,wt=leggauss(ntheta)
    lt=(lt+1)*math.pi; wt=wt*math.pi
    r=lr[:,None,None]; phi=lp[None,:,None]; theta=lt[None,None,:]
    # exact transverse disk normalization on the R38 odd Bessel mode
    norms=np.sum(wr*lr*j1(J11*lr)**2)*math.pi
    w_rphi=(wr*lr*j1(J11*lr)**2)[:,None]*(wp*np.cos(lp)**2)[None,:]/norms
    # Retain exactly the R39 flat cutoff Gaussian W(r).
    def flat_b(x):
        a=np.asarray(x); v=(a-.90)/.09
        out=np.ones_like(a)
        inside=(a>.90)&(a<.99)
        if np.any(inside):
            vv=v[inside]
            ep=np.exp(-1/np.clip(vv,1e-300,None))
            em=np.exp(-1/np.clip(1-vv,1e-300,None))
            out[inside]=em/(em+ep)
        out[a>=.99]=0
        return out
    W=np.exp(-r*r/2)*flat_b(r)
    rcos= r*np.cos(phi-theta/2)
    zlab= r*np.sin(phi-theta/2)
    rho= R + rcos
    x2=rho*rho+zlab*zlab
    dp=np.sqrt(x2+s*s-2*s*rho*np.cos(theta))
    dm=np.sqrt(x2+s*s+2*s*rho*np.cos(theta))
    coul=(1/dp-1/dm)
    f=np.exp(-1j*theta)
    alpha=np.sum(w_rphi[:,:,None]*wt[None,None,:]*f*coul)/(2*math.pi)
    tan=np.sum(w_rphi[:,:,None]*wt[None,None,:]*f*np.cos(theta)*W/rho)/(2*math.pi)
    mw=np.sum(wr*lr*j1(J11*lr)**2*np.exp(-lr*lr/2)*flat_b(lr))/np.sum(wr*lr*j1(J11*lr)**2)
    return {'nr':nr,'nphi':nphi,'ntheta':ntheta,'point_charge_matrix_re':alpha.real,
            'point_charge_matrix_im':alpha.imag,
            'tangential_current_C_over_hbar':float(2*tan.real),
            'tangential_current_im':float(2*tan.imag),
            'R39_compact_Gaussian_m1':float(mw),
            'tangential_lower_C_over_hbar':float(mw/R*(1-2/(R-1)))}

results={
 'R_over_a':R, 's_over_a':s, 'delta_over_a':delta,
 'geometric_error_terms':err,'error_epsilon':eps,
 'rigorous_coulomb_lower_dimensionless':lower,
 'tangential_lower_prefactor':1-2/(R-1),
 'quadrature': [integrate(64,64,96),integrate(112,96,144),integrate(176,128,192)],
}
print(json.dumps(results,indent=2))
with open(Path(__file__).resolve().parent/'verification_03.json','w') as f: json.dump(results,f,indent=2)

# Finite reproducible structural checks, separately enumerated from symbolic proofs.
from fractions import Fraction
TESTS=[]
def test(label, condition):
    assert bool(condition),label
    TESTS.append(label)

rat_eps=Fraction(1541,6859)+Fraction(100,6561)+Fraction(40000,1799**2)
test('Exact rational epsilon is below 1/2',rat_eps<Fraction(1,2))
test('Exact rational epsilon agrees with floating expression',abs(float(rat_eps)-eps)<1e-15)
test('Uniform Coulomb lower bound positive',lower>0)
test('Closed-form bound agrees with exact rational lower',abs(float(Fraction(1,200)*(Fraction(1,2)-rat_eps))-lower)<1e-15)
Q=results['quadrature']; targets=[]
for i,r in enumerate(Q):
    test(f'Positive point-charge Fourier matrix #{i}',r['point_charge_matrix_re']>lower)
    test(f'Coulomb imaginary part vanishes within quadrature #{i}',abs(r['point_charge_matrix_im'])<1e-14)
    test(f'Positive finite Gaussian tangential current bound #{i}',r['tangential_current_C_over_hbar']>r['tangential_lower_C_over_hbar'])
    test(f'Tangential matrix is real within quadrature #{i}',abs(r['tangential_current_im'])<1e-14)
    test(f'Compact radial Gaussian positive overlap #{i}',r['R39_compact_Gaussian_m1']>.8)
    targets.append(r['point_charge_matrix_re'])
test('Point-charge three-grid convergence',max(targets)-min(targets)<1e-12)
test('R39 compact Gaussian radial overlap regenerated',abs(Q[-1]['R39_compact_Gaussian_m1']-.8488229384940957)<1e-7)

# The complete local SU(2) + nonlocal X⊗Z Lie algebra should have dimension 15.
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],dtype=complex)
Y=np.array([[0,-1j],[1j,0]],dtype=complex)
Z=np.diag([1,-1]).astype(complex)
gen=[np.kron(P,I) for P in (X,Y,Z)]+[np.kron(I,P) for P in (X,Y,Z)]+[np.kron(X,Z)]
def vec(a):
    b=a.reshape(-1)
    return np.concatenate([b.real,b.imag])
def dim(ms):
    return np.linalg.matrix_rank(np.array([vec(m) for m in ms]),tol=1e-9)
basis=[]
def admit(a):
    a=(a+a.conj().T)/2
    if np.linalg.norm(a)<1e-10:return False
    if dim(basis+[a])>len(basis):
        basis.append(a)
        return True
    return False
for g in gen:admit(g)
while True:
    old=len(basis)
    src=basis.copy()
    for x in src:
        for y in src:
            admit(1j*(x@y-y@x))
            if len(basis)==15:break
        if len(basis)==15:break
    if len(basis)==old or len(basis)==15:break
test('The seven projected ideal generators span su(4)',dim(basis)==15)

# Check the Cauchy--Binet pure-state two-subminor identity by direct arithmetic.
rng=np.random.default_rng(20261013)
for i in range(3):
    a=rng.normal(size=(4,5))+1j*rng.normal(size=(4,5))
    a=a/np.linalg.norm(a)
    rho=a@a.conj().T
    purity_deficit=(1-np.trace(rho@rho).real)
    minors=0.
    for ii in range(4):
        for jj in range(ii+1,4):
            for kk in range(5):
                for ll in range(kk+1,5):
                    minors+=abs(a[ii,kk]*a[jj,ll]-a[ii,ll]*a[jj,kk])**2
    test(f'Cauchy-Binet purity identity trial #{i}',abs(purity_deficit-2*minors)<1e-13)

results['new_test_count']=len(TESTS)
results['new_test_labels']=TESTS
results['projected_control_lie_dimension']=int(dim(basis))
with open(Path(__file__).resolve().parent/'verification_03.json','w') as f:json.dump(results,f,indent=2)
print('R41_NEW_TESTS_PASS:',len(TESTS),'su4_dim=',dim(basis))
