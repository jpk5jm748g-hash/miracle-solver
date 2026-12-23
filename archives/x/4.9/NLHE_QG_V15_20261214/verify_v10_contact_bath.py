"""Exact contact bounds, independent scattering amplitude checks and stationary bath residual.
The contact bounds use rational arithmetic; the bath matrix benchmark is numerical.
"""
from fractions import Fraction as F
from pathlib import Path
import json, numpy as np
from scipy.linalg import eigh
P=Path(__file__).parent
# Fermi pocket: mu=sqrt(2)+.002. All inequalities use outward rational endpoints.
lo=F(1414213562373095,10**15)+F(1,500); hi=F(1414213562373096,10**15)+F(1,500)
assert (lo-F(1,500))**2<2<(hi-F(1,500))**2
# projection is |v|,|w|<0.1, and |u|<0.1 by dispersion.
a=F(1,10); coshi=1-a*a/2+a**4/24
assert 2*(1-coshi)>hi**2-2
# inner tangential square |v|,|w| <= .02 is inside propagating domain
b=F(1,50);mhi=1+b*b
assert lo**2-mhi**2>1
cmin=(lo**2-mhi**2-5)/4;cmax=(hi**2-1-5)/4
assert cmin>-1 and cmax<0
sinlo=F(1,25);assert (1+cmin)*(1-cmax)>sinlo**2
assert 8*(lo+1)*sinlo/(hi**2-1)>F(7,10)
assert 8*(hi+1+a*a)*a<F(21,10)
fluxlo=(2*b)**2*F(7,10)/8**3
fluxhi=(2*a)**2*F(21,10)/6**3
assert fluxlo>F(2,10**6) and fluxhi<F(4,10**4)
# Independent real-space scattering boundary and unit-flux check at sample tangential k.
contact=[]
mu=np.sqrt(2)+.002
for v,w in [(0.,0.),(.01,.02),(.025,.03)]:
    m=3-np.cos(v)-np.cos(w); c=(mu**2-m*m-5)/4;k=np.arccos(c)
    for ep in [.1,.01,.001]:
        A=ep*(mu+m);r=-(1+2*np.exp(-1j*k)+1j*A)/(1+2*np.exp(1j*k)+1j*A)
        prob=8*A*np.sin(k)/((1+2*c)**2+(2*np.sin(k)+A)**2)
        residual=(4*c+1+1j*A)*(1+r)-2*(np.exp(1j*k)+r*np.exp(-1j*k))
        assert abs(residual)<1e-14 and abs(1-abs(r)**2-prob)<1e-14
        contact.append([v,w,ep,prob,prob/ep,abs(residual)])
# Actual finite Hamiltonian stationary fermionic reset at a fixed positive relaxation rate.
# Random finite box 3 x 3 x 2, 36 orbitals, correlated Gaussian scalar disorder.
rng=np.random.default_rng(1026);sites=[(x,y,z) for x in range(3) for y in range(3) for z in range(2)];m=len(sites);n=2*m
sz=np.diag([1.,-1.]);sx=np.array([[0.,1.],[1.,0.]]);H=np.kron(np.eye(m),2*sx+3*sz);idx={s:i for i,s in enumerate(sites)}
for i,s in enumerate(sites):
    for k,A in enumerate([np.array([[0.,0.],[1.,0.]]),sz/2,-sz/2]):
        p=list(s);p[k]+=1;j=idx.get(tuple(p))
        if j is not None:H[2*i:2*i+2,2*j:2*j+2]=A;H[2*j:2*j+2,2*i:2*i+2]=A.T
xyz=np.array(sites);cov=.15**2*np.exp(-np.sum((xyz[:,None]-xyz[None,:])**2,axis=2)/2)
H+=np.diag(np.repeat(rng.multivariate_normal(np.zeros(m),cov),2))
X=np.diag(np.repeat(xyz[:,0],2));Y=np.diag(np.repeat(xyz[:,1],2));Jx=1j*(H@X-X@H)
beta=4.;gam=.3
E,U=eigh(H);f=1/(1+np.exp(beta*(E-mu)));F0=(U*f)@U.T

def delta(A):return 1j*(Y@A-A@Y)

def R(A,H,E=None,U=None):
    if E is None:E,U=eigh(H)
    return U@((U.conj().T@A@U)/(gam+1j*(E[:,None]-E[None,:])))@U.conj().T
B1=R(delta(F0),H,E,U);B2=R(delta(B1),H,E,U)
checks=[]
for field in [1e-2,5e-3,1e-3]:
    HE=H+field*Y;rho=gam*R(F0,HE)
    res=gam*(rho-F0)+1j*(HE@rho-rho@HE)
    appr=F0-field*B1+field**2*B2
    err=np.linalg.norm(rho-appr,2);bound=field**3/gam*np.linalg.norm(delta(B2),2)
    eig=np.linalg.eigvalsh(rho);assert eig.min()>-1e-12 and eig.max()<1+1e-12
    assert np.linalg.norm(res,2)<1e-12 and abs(np.trace(rho-F0))<1e-12
    assert err<=bound+1e-13
    checks.append(dict(field=field,exact_residual=float(np.linalg.norm(res,2)),expansion_error=float(err),residual_bound=float(bound),quadratic_current=float(np.trace(Jx@B2).real/m),density_error=float(abs(np.trace(rho-F0)))))
result=dict(contact_flux_lower=str(fluxlo),contact_flux_upper=str(fluxhi),contact_numerical=contact,bath_checks=checks,notes='Contact flux is unnormalized density-of-states measure, dimensionless. Bath check floating point; analytical theorem not certified by matrix sampling.')
(P/'certificate_v10_contact_bath.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS contact rational flux bounds',float(fluxlo),float(fluxhi));print('PASS stationary reset checks',checks)
