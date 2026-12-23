#!/usr/bin/env python3
"""Finite-matrix regressions and exact moment-preserving counterexamples.
Not a computation of interacting thermodynamic dc or a test of all disorder samples.
"""
from pathlib import Path
import json, numpy as np, sympy as sp
from scipy.linalg import eigh
from scipy.special import expit
root=Path(__file__).resolve().parent
# Independently check Gaussian grouping in the occupation basis, including Z2 seam.
L=3; dim=2**(2*L); t=1.; U=3.2; mu=.25; v=np.array([.37,-.8,1.41])
c=[]
for i in range(2*L):
    a=np.zeros((dim,dim))
    for j in range(dim):
        if j>>i&1:a[j^(1<<i),j]=(-1)**((j&((1<<i)-1)).bit_count())
    c.append(a)
n=[c[2*x].T@c[2*x]+c[2*x+1].T@c[2*x+1] for x in range(L)]
ons=[U*(c[2*x].T@c[2*x])@(c[2*x+1].T@c[2*x+1])-mu*n[x] for x in range(L)]
B=[sum(c[2*((x+1)%L)+(1-r if x==L-1 else r)].T@c[2*x+r] for r in (0,1)) for x in range(L)]
H0=sum(ons)-t*sum(a+a.T for a in B); J=1j*t*sum(a-a.T for a in B)
Dpot=sum(v[x]*n[x] for x in range(L)); H=H0+Dpot
charge=np.array([np.diag(a) for a in n]); changes=charge[:,:,None]-charge[:,None,:]
scalar=np.einsum('x,xij->ij',v,changes); assert np.max(abs(changes))<=2
A=J.copy(); Bword=J.copy(); errors=[]; relative=[]
for k in range(1,6):
    A=H@A-A@H
    Bword=H0@Bword-Bword@H0+scalar*Bword
    err=float(np.max(abs(A-Bword))); errors.append(err); relative.append(err/max(1.,float(np.max(abs(A)))))
assert max(relative)<5e-13
# The exact Gaussian L^{2r} scalar factor bound used in the proof.
for k in range(1,25):
    for r in range(1,k+1):
        exact=2*np.sqrt(k+2)*float(sp.factorial2(2*r-1))**(1/(2*r))
        assert exact<=4*(k+2)
# Exact rational moment-preserving compactly-supported densities.
N=4; edges=[(sp.Rational(51+9*j,100),sp.Rational(56+9*j,100)) for j in range(N+1)]
B=sp.Matrix(N+1,N+1,lambda k,j:2*(edges[j][1]**(2*k+1)-edges[j][0]**(2*k+1))/(2*k+1)); assert B.det()!=0
base=sp.Matrix([sp.Rational(1,2*k+1) for k in range(N+1)])
no=[]
for d in map(sp.Rational,[0,1,10,100]):
    eps=sp.Rational(1,2)
    while True:
        u=sp.Matrix([2*(d-sp.Rational(1,2))*eps**(2*k+1)/(2*k+1) for k in range(N+1)])
        cc=-B.inv()*u
        if max(map(abs,cc))<sp.Rational(1,2):break
        eps/=2
    assert base+u+B*cc==base
    no.append(dict(slope=str(d),epsilon=str(eps),minimum_corrected_density=float(sp.Rational(1,2)+min(cc)),exact_moment_residual='0'))
atom=sp.Rational(1,2)
while True:
    u=sp.Matrix([atom]+[0]*N); cc=-B.inv()*u
    if max(map(abs,cc))<sp.Rational(1,2):break
    atom/=2
assert base+u+B*cc==base
# Finite-volume insulating current identities and resolved zero limit.
rng=np.random.default_rng(27011); L=4; V=L**3; coords=np.array(list(np.ndindex((L,L,L)))); loc={tuple(x):i for i,x in enumerate(coords)}
W=900.; ts=np.array([1.,.7,.4]); h=np.diag(rng.normal(0,W,V)-mu)
for i,x in enumerate(coords):
    for nu,tt in enumerate(ts):
        y=x.copy(); y[nu]+=1
        if tuple(y) in loc:h[i,loc[tuple(y)]]=h[loc[tuple(y)],i]=-tt
X=np.diag(coords[:,0]); j=1j*(h@X-X@h); P=(h@X+X@h)/2; jQ=(h@j+j@h)/2
force_err=float(np.max(abs(1j*(h@P-P@h)-jQ))); assert force_err<1e-8
E,O=eigh(h); dE=E[:,None]-E[None,:]; de_mask=abs(dE)>1e-10
xe=O.T@X@O; pe=O.T@P@O; je=O.T@j@O; jqe=O.T@jQ@O
charge_err=float(np.max(abs(je-1j*dE*xe))); heat_err=float(np.max(abs(jqe-1j*dE*pe)))
assert charge_err<1e-8 and heat_err<1e-5
beta=.02; f=expit(-beta*E); w=np.empty_like(dE); dd=f[None,:]-f[:,None]; w[de_mask]=dd[de_mask]/(beta*dE[de_mask]); w[~de_mask]=np.broadcast_to((f*(1-f))[:,None],dE.shape)[~de_mask]; assert w.min()>-1e-12 and w.max()<=.25+1e-12
rows=[]
for label,C,P_e in [('charge',je,xe),('heat',jqe,pe)]:
    wt=2*w*abs(C)**2/V; wt[~de_mask]=0
    I=float(np.sum(wt[de_mask]/dE[de_mask]**2)); I_position=float(2*np.sum(w[de_mask]*abs(P_e[de_mask])**2)/V)
    assert abs(I-I_position)<1e-8*max(1.,I_position)
    arr=[]
    for eta in [10.,1.,.1,.01,.001]:
        val=float(np.sum(wt/(eta**2+dE**2)))
        assert val<=I+1e-12*max(1.,I)
        arr.append(dict(eta=eta,A_over_eta=val))
    assert abs(arr[-1]['A_over_eta']-I)<1e-5*max(1.,I)
    rows.append(dict(current=label,inverse_square_moment=I,position_identity_relative_error=abs(I-I_position)/max(I_position,1e-30),values=arr))
s=.5; cs=1+2/(np.sqrt(2*np.pi)*(1-s)); q=2*cs*W**(-s)*sum(ts**s); assert q<1
# Diffusive-scale counterexample: exact outer current mass and limiting cosine, numerical Poisson evaluation.
from scipy.integrate import quad
b=2.; scale=[]
for ell in [.2,.1,.05,.02,.01]:
    z=ell**2; mass=ell-ell**2; central=(1-mass)*b*b*ell**2
    A=quad(lambda x:z/(z*z+x*x),ell,1,epsabs=1e-12)[0]+central*z/(z*z+b*b*ell**4)
    scale.append(dict(ell=ell,A_at_ell_squared=A,error_from_limit=abs(A-b*b/(1+b*b))))
assert scale[-1]['error_from_limit']<.03
result=dict(disorder_grouping_max_abs_error=max(errors),disorder_grouping_max_relative_error=max(relative),gaussian_norm_bound='passed for 1<=r<=k<=24',moment_examples=no,atom_mass=str(atom),atom_moment_residual='0',localization_threshold_q=float(q),finite_open_cube_volume=V,heat_polarization_commutator_error=force_err,charge_eigenbasis_error=charge_err,heat_eigenbasis_error=heat_err,finite_inverse_moment_tests=rows,diffusive_scale_spectral_example=scale,limitations='finite floating-point checks; no thermodynamic interacting dc calculation')
(root/'verified_v12_results.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
