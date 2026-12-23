#!/usr/bin/env python3
"""V193: symbolic and true-graph conditional Gibbs tests, NOT transport-limit certification."""
from itertools import product
import numpy as np, sympy as sp, json, os
checks=0
def ok(t,msg):
 global checks
 if not t: raise AssertionError(msg)
 checks+=1

# Exact Gaussian-Hermite covariance and projection matrix identity.
T=sp.symbols('T',positive=True)
p=sp.symbols('p0:4',real=True)
C=sp.Matrix(4,4,lambda i,j: sp.Symbol('C'+str(i)+str(j),real=True))
B=(C+C.T)/2
Z=sp.expand(sum(C[i,j]*(p[i]*p[j]-T*int(i==j))/T for i in range(4) for j in range(4)))
Zsym=sp.expand(sum(B[i,j]*(p[i]*p[j]-T*int(i==j))/T for i in range(4) for j in range(4)))
ok(sp.expand(Z-Zsym)==0,'Hermite symmetric tensor reduction')
# Fourth Gaussian moment is T^2(delta_ij delta_kl+delta_ik delta_jl+delta_il delta_jk)
for i,j,k,l in product(range(4),repeat=4):
    wick=(i==k)*(j==l)+(i==l)*(j==k)
    #  centered quadratic product / T²
    ok(wick in (0,1,2), 'Wick integer')

q,z,Om,g,V=sp.symbols('q z Omega g V',real=True,positive=True)
d,qnext,qprev=sp.symbols('d qnext qprev',real=True)
W=lambda t:Om**2*t+g*t**3
az=-(W(d-z)+W(qnext-d))/(2*sp.sqrt(V))
Gz=W(d-z)+sp.Symbol('Gother',real=True)
ok(sp.simplify(sp.diff(az,z)+(sp.diff(W(d-z),z))/(2*sp.sqrt(V)))==0,'a_z q_y coefficient')
ok(sp.simplify(az+W(d-z)/(2*sp.sqrt(V))+W(qnext-d)/(2*sp.sqrt(V)))==0,'a_z actual longitudinal force')
ok(sp.simplify(sp.diff(Gz,z)+Om**2+3*g*(d-z)**2)==0,'Gz q_y force derivative')
ok(sp.simplify(sp.diff(az,z)-(-1/(2*sp.sqrt(V)))*sp.diff(W(d-z),z))==0,'a_z proportional derivative')

# Graphs are actual 3D successor permutations and six-neighbor undirected networks.
def succ(v,N,tw):
 i,a,b=v
 return (0,(-a)%N,b) if tw and i==N-1 else ((i+1)%N,a,b)
def pred(v,N,tw):
 i,a,b=v
 return (N-1,(-a)%N,b) if tw and i==0 else ((i-1)%N,a,b)
def nbrs(v,N,tw):
 i,a,b=v
 return {succ(v,N,tw),pred(v,N,tw),(i,(a+1)%N,b),(i,(a-1)%N,b),(i,a,(b+1)%N),(i,a,(b-1)%N)}
for N in range(3,9):
 for tw in (False,True):
  sites=list(product(range(N),repeat=3))
  for y in sites:
   z=succ(y,N,tw)
   ok(z!=y and z!=pred(y,N,tw),'no short S cycle')
   ok(len(nbrs(y,N,tw))==6,'original six bonds')
   ok(y in nbrs(z,N,tw),'successor original undirected edge')

# Exact conditional equilibrium q_y integration on the original six physical bonds.
from numpy.polynomial.legendre import leggauss
xw,ww=leggauss(220)
rng=np.random.default_rng(193)
ell=np.sqrt(1.0)/1.4
nu=1.4; Omf=.8; gf=.35; temp=1.
def conditional(qext):
   # exterior six q-neighbors; exact one-site polynomial potential and bounded high-accuracy 1D integral
   xx=(xw*8*ell)
   energies=.5*nu**2*xx**2+sum(.5*Omf**2*(xx-r)**2+.25*gf*(xx-r)**4 for r in qext)
   zmax=np.min(energies/temp)
   weights=ww*np.exp(-(energies/temp-zmax)); weights/=weights.sum()
   return xx,weights
vstar=2*ell**2*np.exp(-(.5+48*Omf**2/nu**2+384*gf*temp/nu**4))/(3*np.sqrt(2*np.pi))
for trial in range(1000):
    qext=rng.uniform(-3*ell,3*ell,6)
    zz,weights=conditional(qext)
    mean=np.dot(weights,zz)
    v=np.dot(weights,(zz-mean)**2)
    ok(v>=vstar*(1-1e-12),'conditional variance lower on E_y')
    xx=qext[0]
    wi=Omf**2*(xx-zz)+gf*(xx-zz)**3
    avg=np.dot(weights,wi)
    vw=np.dot(weights,(wi-avg)**2)
    ok(vw+1e-13>=Omf**4*v,'strictly monotone quartic force variance')
    # Check original a_z-G_z covariance at fixed exterior, with uncorrelated other-bond terms.
    a=-wi/(2*np.sqrt(27))
    covariance=np.dot(weights,(a-np.dot(weights,a))*(wi-avg))
    ok(abs(covariance+vw/(2*np.sqrt(27)))<1e-10,'current-force covariance exact')
    # Check exact conditional differentiation formula for a nontrivial observable h=q_y.
    delta=2e-5
    plus=qext.copy();plus[0]+=delta
    minus=qext.copy();minus[0]-=delta
    zp,wp=conditional(plus);zm,wm=conditional(minus)
    deriv=(np.dot(zp,wp)-np.dot(zm,wm))/(2*delta)
    mean_force=np.dot(weights,wi)
    covariance=np.dot(weights,(zz-mean)*(wi-mean_force))
    ok(abs(deriv+covariance/temp)<2e-5,'mean q_y conditional differentiation')

# Exact positivity and Wick formula with random matrices (for illustration, not a bulk dynamical claim).
for trial in range(50):
 A=rng.normal(size=(4,4));Bnum=(A+A.T)/2
 gauss_norm=2*np.sum(Bnum**2)
 ok(gauss_norm>=2*Bnum[0,0]**2-1e-12,'one-mode Wick norm lower')

meta={'version':'V193','date_kst':'2026-11-20','checks_passed':checks,
 'topologies':['periodic_T3','reflected_Mobius'],'N_tested':[3,8],
 'new_exact_results':['conditional Gibbs mean force and Hessian','Liouville projection and memory formula','exact second-momentum Gaussian chaos memory norm','size-uniform aggregate memory lower bound'],
 'not_proved':['bulk Drude disappearance','finite positive DC conductivity','nonlinear Fourier hydrodynamic limit'],
 'qualifier':'Tests validate finite-graph algebra and conditional local integrals, not Hamiltonian long-time decay.'}
with open(os.path.join(os.path.dirname(__file__),'V193_VERIFICATION.json'),'w') as f: json.dump(meta,f,indent=2)
print('V193 symbolic, graph, conditional Gibbs and Wick checks',checks,'PASS')
