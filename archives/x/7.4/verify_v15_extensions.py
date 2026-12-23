"""Atomic-limit Weyl, heat-current and high-temperature coefficient regressions.
Floating-point tests; not a certified fixed-hopping thermodynamic dc computation.
"""
import json, math, platform, sys
from pathlib import Path
import numpy as np
import scipy
from scipy.special import roots_hermitenorm, logsumexp, gammaln, eval_genlaguerre
from scipy.stats import skellam
from scipy.optimize import brentq
root=Path(__file__).resolve().parent
# Exact displaced-number matrix element formula, independently sum thermal transitions.
errs=[]; omitted=[]
for beta,om,g in [(0.6,1.3,.7),(1.7,.8,.9),(2.,2.,.3)]:
    a=(g/om)**2; n=100; r=np.arange(n); R=np.arange(n)[:,None]; S=np.arange(n)[None,:]
    lo=np.minimum(R,S); hi=np.maximum(R,S); diff=hi-lo
    w=np.exp(-a+gammaln(lo+1)-gammaln(hi+1)+diff*np.log(a))*eval_genlaguerre(lo,diff,a)**2
    prob=-np.expm1(-beta*om)*np.exp(-beta*om*r)
    w=w*prob[:,None]; omitted.append(float(1-w.sum()))
    nb=1/np.expm1(beta*om)
    for th in [0.,.2,1.,2.,3.]:
        actual=np.sum(w*np.exp(1j*th*(S-R)))
        exact=np.exp(a*((nb+1)*(np.exp(1j*th)-1)+nb*(np.exp(-1j*th)-1)))
        errs.append(float(abs(actual-exact))); assert errs[-1]<1e-10
# Independent two-site electronic heat-polarization algebra (g=0).
# Local occupation ordering is up, down, up, down; 16 states.
energy_err=[]
for v,w,U,mu in [(.4,-.9,2.3,.7),(-.1,.2,-1.2,-.3),(1.,1.,3.,2.)]:
    n=np.array([[(i>>j)&1 for j in range(4)] for i in range(16)])
    ex=U*n[:,0]*n[:,1]+(v-mu)*(n[:,0]+n[:,1]); ey=U*n[:,2]*n[:,3]+(w-mu)*(n[:,2]+n[:,3])
    H0=np.diag(ex+ey); P0=np.diag(ey); Np=np.diag(n[:,2]+n[:,3]); H1=np.zeros((16,16))
    for i in range(16):
        for src,dst in [(0,2),(1,3),(2,0),(3,1)]:
            if ((i>>src)&1) and not ((i>>dst)&1):
                k=i^(1<<src); j=k|(1<<dst)
                H1[j,i]=-(-1)**((i&((1<<src)-1)).bit_count()+(k&((1<<dst)-1)).bit_count())
    comm=lambda a,b:a@b-b@a
    J=1j*comm(H1,Np); Q=1j*(comm(H0,H1/2)+comm(H1,P0))
    for j,i in zip(*np.nonzero(J)):
        forward=(n[j,2]+n[j,3])>(n[i,2]+n[i,3]); de=(ey[j]-ey[i]-ex[j]+ex[i])/2
        e=de if forward else -de
        energy_err.append(float(abs(Q[j,i]-e*J[j,i])))
assert max(energy_err)<1e-12
# Gaussian convolution and quadrature in conditional Gaussian at resonance.
# Test two Hermite resolutions; omitted phonon-number tails bounded by probability mass.
U=2.4; W=.32; om=1.2; p=.3; t1=1.; m=4*p*(1-p)
occup=np.array([[0,0],[0,1],[1,0],[1,1]])
phi=lambda s:np.exp(-np.asarray(s)**2/(4*W*W))/(2*np.sqrt(np.pi)*W)
def rule(order):
    x,w=roots_hermitenorm(order); return x,w/np.sqrt(2*np.pi)
def probs(v,beta,z,ep):
    v=np.asarray(v); n=occup.sum(axis=1); d=occup.prod(axis=1)
    logs=-beta*(U*d+v[...,None]*n-ep*n*n)+z*n
    return np.exp(logs-logsumexp(logs,axis=-1,keepdims=True))
def density(beta,g,order):
    ep=g*g/om; x,h=rule(order); n=occup.sum(axis=1)
    z=brentq(lambda z: np.dot(h,probs(W*x,beta,z,ep)@n)-2*p,-100,100,xtol=1e-13)
    return z

def coeff(beta,g,order):
    ep=g*g/om; u=U-2*ep; x,h=rule(order); z=density(beta,g,order)
    if g==0: ks=np.array([0]); q=np.array([1.])
    else:
        nb=1/np.expm1(beta*om); a=2*(g/om)**2; ks=np.arange(-60,61); q=skellam.pmf(ks,a*(nb+1),a*nb)
    # For omitted k, the Gaussian envelope itself gives an independent uniform bound.
    delta=u*(occup[:,1,None]-occup[None,:,1]) # only use a,b separately below
    out=0.
    for a in [0,1]:
        for b in [0,1]:
            s=u*(b-a)+om*ks; v=s[:,None]/2+W*x[None,:]/np.sqrt(2); w=v-s[:,None]
            integr=(probs(v,beta,z,ep)[...,2+a]*probs(w,beta,z,ep)[...,b])@h
            out+=4*t1*t1*np.sum(q*phi(s)*integr)
    return float(out),float(z)
rows=[]; qerr=[]
for g in [0.,.8]:
    u=U-2*g*g/om
    if g==0: F=(p*p+(1-p)**2)*phi(0)+2*p*(1-p)*phi(U)
    else:
        k=np.arange(-60,61); F=om/(2*abs(g)/np.sqrt(om)*np.sqrt(2*np.pi))*sum(p**(a+b)*(1-p)**(2-a-b)*np.sum(phi(u*(b-a)+om*k)) for a in [0,1] for b in [0,1])
    for beta in [1.,.1,.01,.001]:
        f,z=coeff(beta,g,96); ff,_=coeff(beta,g,144); qerr.append(abs(f-ff)); assert abs(f-ff)<2e-10
        scaled=f/(m*F*(np.sqrt(beta) if g else 1))
        rows.append(dict(g=g,beta=beta,beta_mu=z,d=f,ordered_sigma=float(np.pi*beta*f),F=float(F),scaled_ratio=float(scaled)))
    assert abs(rows[-1]['scaled_ratio']-1)<.003
# Resonance heat matrix by independent two-number sums at moderate beta.
beta=.8; g=.8; ep=g*g/om; u=U-2*ep; z=density(beta,g,96); x,h=rule(96); nb=1/np.expm1(beta*om); a0=(g/om)**2
ks=np.arange(-22,23); rr=skellam.pmf(ks,a0*(nb+1),a0*nb); M=np.zeros((2,2))
for a in [0,1]:
 for b in [0,1]:
    for i,kx in enumerate(ks):
     for j,ky in enumerate(ks):
        s=u*(b-a)+om*(kx+ky); v=s/2+W*x/np.sqrt(2); w=v-s
        e=(v+w-2*z/beta-2*ep+u*(a+b)+om*(ky-kx))/2
        weight=4*t1*t1*rr[i]*rr[j]*phi(s)*probs(v,beta,z,ep)[:,2+a]*probs(w,beta,z,ep)[:,b]*h
        M+=np.array([[weight.sum(),weight@e],[weight@e,weight@(e*e)]])
f,_=coeff(beta,g,96); assert abs(M[0,0]-f)<1e-10
assert np.linalg.eigvalsh(M)[0]>0
result=dict(scope='finite Fock-number sum and electronic algebra regression; Gaussian quadrature of the analytical ordered coefficient, not rigorous interval quadrature or fixed-hopping dc',python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),weyl_checks=len(errs),max_weyl_residual=max(errs),max_missing_fock_weight=max(abs(x) for x in omitted),heat_polarization_checks=len(energy_err),max_heat_polarization_residual=max(energy_err),max_quadrature_discrepancy=max(qerr),high_temperature_examples=rows,atomic_heat_matrix=M.tolist(),atomic_heat_eigenvalues=np.linalg.eigvalsh(M).tolist(),heat_charge_consistency=abs(M[0,0]-f),external_solver=False)
(root/'verified_v15_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
