#!/usr/bin/env python3
"""Reproducible auxiliary checks for V176 finite Hamiltonian-orbit Drude readout.

Numerical tests are NOT proofs of true g>0 Drude-zero or infrared mixing.
The mathematical V176 proof is contained in V176...ADDITION.tex.
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(17620261106)
checks=[]

def test(label, predicate, info=None):
    assert bool(predicate), (label,info)
    checks.append(label)

def F(a,r,R):
    if abs(a)<1e-7:
        return (R*R-r*r)/2-a*(R**3-r**3)/3+a*a*(R**4-r**4)/8-a**3*(R**5-r**5)/30
    return ((1+a*r)*math.exp(-a*r)-(1+a*R)*math.exp(-a*R))/(a*a)

def K(s,t,r,R):
    return F(s+t,r,R)-2*F(s+2*t,r,R)-2*F(2*s+t,r,R)+4*F(2*s+2*t,r,R)

def k(eta,t):
    return math.exp(-eta*t)-2*math.exp(-2*eta*t)

def Bs(eta,omega,S):
    return -np.expm1(-(eta-1j*omega)*S)/(eta-1j*omega)-2*(-np.expm1(-(2*eta-1j*omega)*S))/(2*eta-1j*omega)

def Bh(eta,omega,S,h):
    L=round(S/h)
    z=(eta-1j*omega)*h
    z2=(2*eta-1j*omega)*h
    return h*(np.expm1(-L*z)/np.expm1(-z)-2*np.expm1(-L*z2)/np.expm1(-z2))

def Q_spec(weights,frequencies,S,r,R,h=None):
    def integrand(eta):
        B=Bs(eta,frequencies,S) if h is None else Bh(eta,frequencies,S,h)
        return 3*eta*float(np.dot(weights,np.abs(B)**2))
    return quad(integrand,r,R,epsabs=4e-10,epsrel=4e-10,limit=140)[0]

# Scalar regulator primitive, integration and positive finite Gram kernel.
for i in range(120):
    r=float(rng.uniform(.09,1.1)); R=float(r+rng.uniform(.1,2.)); a=float(rng.uniform(0,8))
    n=quad(lambda eta: eta*math.exp(-eta*a),r,R,epsabs=1e-13)[0]
    test('primitive_'+str(i),abs(F(a,r,R)-n)<1e-9)

for i in range(85):
    r=float(rng.uniform(.15,.8));R=float(r+rng.uniform(.6,2.3))
    ts=np.sort(rng.uniform(0,1.8,4))
    A=np.array([[K(s,t,r,R) for t in ts] for s in ts])
    test('kernel_symmetry_'+str(i), np.max(np.abs(A-A.T))<1e-12)
    test('kernel_PSD_'+str(i),np.linalg.eigvalsh(A).min()>-1.2e-12,
         float(np.linalg.eigvalsh(A).min()))
    u=rng.normal(size=4)
    q=float(3*u@A@u)
    integral_quad=quad(lambda eta:3*eta*(sum(u[j]*k(eta,ts[j]) for j in range(4)))**2,r,R)[0]
    test('positive_gram_quad_'+str(i),abs(q-integral_quad)<1e-9)

# Direct stationary positive spectral measures: check finite-time-mesh L2 bound.
for n,reps in [(2,25),(3,15)]:
    S=n*n;h=n**-6;r=1/n;R=n
    for i in range(reps):
        om=np.array([0.,float(rng.uniform(.1,2)),float(rng.uniform(2,5))])
        w=np.array([float(rng.uniform(.01,1)),float(rng.uniform(.1,1)),float(rng.uniform(.1,1))])
        m=float(w.sum());m2=float(np.dot(w,om*om))
        qexact=Q_spec(w,om,S,r,R)
        qmesh=Q_spec(w,om,S,r,R,h)
        a=2.5*S*h*math.sqrt(m)
        b=.5*S*h*math.sqrt(m2)
        bound=3*(math.sqrt(m)*(.5*a*(R*R-r*r)+b*(R-r))
                 +a*a*(R**4-r**4)/4+2*a*b*(R**3-r**3)/3+b*b*(R*R-r*r)/2)
        test(f'quadrature_bound_n{n}_{i}',abs(qexact-qmesh)<bound+1e-8,
             (abs(qexact-qmesh),bound))
        C=9*m+4*math.sqrt(m*m2)+m2
        test(f'quadrature_diagonal_n{n}_{i}', abs(qexact-qmesh)<C/n**2+1e-8)

# Exact model-independent spectral weight with a positive zero atom:
# numerical Monte Carlo verifies expectations, NOT original-anharmonic D=0.
n=2; S=n*n;h=n**-6;r=1/n;R=n
frequencies=np.array([0.,.9,2.2]);weights=np.array([.23,.33,.44]);
M=5000
noise=rng.normal(size=(M,5))
times=np.arange(round(S/h))*h
jpaths=(math.sqrt(weights[0])*noise[:,0,None]
  +math.sqrt(weights[1])*(noise[:,1,None]*np.cos(frequencies[1]*times)+noise[:,2,None]*np.sin(frequencies[1]*times))
  +math.sqrt(weights[2])*(noise[:,3,None]*np.cos(frequencies[2]*times)+noise[:,4,None]*np.sin(frequencies[2]*times)))
# integrate regulator by Gaussian quadrature (for validation only); the paper gives an exact elementary matrix.
qper=np.zeros(M)
from numpy.polynomial.legendre import leggauss
nodes,wg=leggauss(140)
etas=.5*(R+r)+.5*(R-r)*nodes
for eta,weight in zip(etas,.5*(R-r)*wg):
    ker=np.exp(-eta*times)-2*np.exp(-2*eta*times)
    bs=h*(jpaths@ker)
    qper+=weight*3*eta*bs*bs
predicted=Q_spec(weights,frequencies,S,r,R,h)
observed=float(qper.mean())
relerr=abs(observed-predicted)
std=float(qper.std(ddof=1))/math.sqrt(M)
test('toy_positive_zero_atom',weights[0]>0)
test('toy_spectral_wavelet_mean',relerr<5*std,(observed,predicted,std))

result={'status':'PASS','checks':len(checks),'test_groups':{'elementary_integrals':120,'PSD_and_regulator_gram':255,
       'physical_clock_spectral_bound':80,'toy_with_nonzero_D':2},
  'toy_spectral_weights':weights.tolist(),'toy_D':float(weights[0]),
  'toy_Q_empirical_mean':observed,'toy_Q_expected':predicted,
  'toy_Q_standard_error':std,'interpretation':'Auxiliary verification only; no true quartic Hamiltonian Drude limit inferred.'}
(ROOT/'V176_VERIFICATION.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
