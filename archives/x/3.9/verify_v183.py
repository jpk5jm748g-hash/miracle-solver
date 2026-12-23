#!/usr/bin/env python3
"""V183: independent checks of finite-clock/all-chaos spectral identities.

The analytical proofs are in the V183 LaTeX module. Numerical tests are
local consistency checks, NOT proofs of quartic-Hamiltonian bulk mixing or D=0.
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import kv, gammaln

counter=0
max_errors={}
def check(p, what):
    global counter
    if not p:
        raise AssertionError(what)
    counter+=1

def h_k(k,t):
    """Exactly normalized k-fold bilateral Laplace convolution density."""
    t=abs(float(t))
    if t<1e-12:
        return math.exp(gammaln(k-.5)-gammaln(k)) / (2*math.sqrt(math.pi))
    v=k-.5
    return math.exp(v*math.log(t/2)-.5*math.log(math.pi)-gammaln(k))*float(kv(v,t))

def wk(t,r,M):
    a=1-r*r
    return sum(a**(k-1)*h_k(k,t) for k in range(1,M+1))

rng=np.random.default_rng(20261112)
# Algebraic spectral identity at finite volume (multiple spectral atoms).
for q in range(2200):
    r=float(rng.uniform(.003,.997))
    M=int(rng.integers(1,60))
    lam=float(math.exp(rng.uniform(-15,15)))
    a=1-r*r
    b=a/(1+lam)
    P=-(math.expm1(M*math.log(b)))/(lam+r*r)  # [1-b^M]/(lam+r²)
    left=(1-lam*P)**2+r*r*lam*P*P
    right=r*r/(lam+r*r)+lam/(lam+r*r)*b**(2*M)
    tol=2e-9*max(1.,abs(left),abs(right))
    check(abs(left-right)<tol,'exact finite Neumann spectral energy')
    check(right>=r*r/(lam+r*r)-tol,'minimum lower bound')
    check(right-r*r/(lam+r*r)<=a**(2*M)+tol,'geometric remainder')

# Laplace convolution inversion: B^k multiplies frequency omega by (1+omega²)^(-k).
for k in range(1,7):
    norm=2*quad(lambda t:h_k(k,t),0,math.inf,epsabs=2e-12,limit=200)[0]
    check(abs(norm-1)<2e-10, f'kernel normalized k={k}')
    for om in [0.0,.13,.61,1.3,2.4,3.7]:
        got=2*quad(lambda t:h_k(k,t)*math.cos(om*t),0,math.inf,epsabs=2e-11,limit=350)[0]
        expected=(1+om*om)**(-k)
        check(abs(got-expected)<2e-9, f'Fourier/Laplace k={k} om={om}')

# Clock Chernoff and geometric diagonal bounds, all n in specified finite stress set.
for n in list(range(4,101))+[128,256,512,1024,4096]:
    M=math.ceil(n*n*math.log(n))
    S=8*n*math.log(n)
    expv=min(S*S/(8*M),S/4)
    check(expv>=7*math.log(n)-1e-12, 'size-uniform clock tail')
    check(2*M*math.exp(-expv)<=4*math.log(n)/n**5*(1+1e-9), 'clock tail diagonal')
    check(2*M*math.log1p(-1/n**2)<=-2*math.log(n)+1e-12,'spectral geometric diagonal')
    if n>=32: check(S<=n*n, 'clock in previous covariance horizon')

# Explicit sampled formula vs exact original skew-adjoint flow for a finite harmonic
# test representation of the generator: this checks the operator identity only.
# The full original interacting quartic model is not simulated here.
for M in [1,2,3,4]:
  for r in [.23,.61]:
    S=18.
    for om in [.21,1.05,2.7]:
      def w(t):return wk(t,r,M)
      transform=2*quad(lambda t:w(t)*math.cos(om*t),0,S,epsabs=1e-10,limit=300)[0]
      # psi_T is (0,-om*transform), since L=[[0,-om],[om,0]], j=(1,0)
      psi_exact=np.array([0.,-om*transform])
      for delta in [.4,.18,.09]:
        cell_count=int(math.ceil(2*S/delta))
        if cell_count%2:cell_count+=1
        ts=np.linspace(-S,S,cell_count+1)
        mids=.5*(ts[:-1]+ts[1:])
        wvals=np.array([w(t) for t in ts]);weights=np.diff(wvals)
        umat=np.vstack((np.cos(om*mids),np.sin(om*mids))).T
        psi=-w(S)*np.array([0.,2*math.sin(om*S)]) + weights@umat
        err=np.linalg.norm(psi-psi_exact)
        check(err <= om*M*(ts[1]-ts[0])+2e-9,
              f'certified sampled even trial M={M},r={r},om={om},delta={delta}')
        check(abs(psi[0])<1e-9, 'parity-even explicit midpoint samples')

# Multi-atom exact optimized residual, and a full flow-time trial on rotation blocks.
for i in range(30):
    n=int(rng.integers(2,9)); om=rng.uniform(.02,4.0,size=n)
    weights=rng.random(n);weights/=weights.sum()
    r=float(rng.uniform(.02,.9)); M=int(rng.integers(1,24))
    lam=om**2; a=1-r*r
    p=(1-(a/(1+lam))**M)/(lam+r*r)
    residual=np.sum(weights*((1-lam*p)**2+r*r*lam*p*p))
    exact=np.sum(weights*r*r/(lam+r*r))
    remainder=np.sum(weights*lam/(lam+r*r)*(a/(1+lam))**(2*M))
    check(abs(residual-exact-remainder)<1e-12,'positive multi-frequency loss')

report={
 'version':'V183','scope':'spectral/finite-time mathematical identity checks only',
 'tests_passed':counter,
 'separate_original_Hamiltonian_infinite_time_claim':'NOT CLOSED',
 'test_kernel':'bilateral Laplace k-fold exact Fourier inversion',
 'test_clock':'analytical Chernoff inequality finite n stress',
 'test_sample':'finite-dimensional unitary Koopman rotation representation, not quartic bulk simulation',
}
Path(__file__).with_name('V183_VERIFICATION.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(report,ensure_ascii=False,indent=2))
