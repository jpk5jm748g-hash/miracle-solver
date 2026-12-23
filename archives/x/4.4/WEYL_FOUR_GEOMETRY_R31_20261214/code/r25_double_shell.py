"""Finite double-shell tests for the analytic rare-event proof, not sampling rates."""
import numpy as np
from scipy.linalg import eigh
from pathlib import Path
from math import sqrt,log,pi
import json
root=Path(__file__).resolve().parents[1];rng=np.random.default_rng(20261201)
sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]],complex);sz=np.diag([1.,-1.]);hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2]
core=[(0,0,z) for z in [-1,0,1]]
def dist(p):return min(sum(abs(x-y) for x,y in zip(p,q)) for q in core)
sites=[(x,y,z) for x in range(-3,4) for y in range(-3,4) for z in range(-4,5) if dist((x,y,z))<=3];ids={p:i for i,p in enumerate(sites)};N=len(sites)
assert sum(dist(p)==1 for p in sites)==14 and sum(dist(p)==2 for p in sites)==34
ix=lambda ps:np.array([2*ids[p]+i for p in ps for i in range(2)])
cl=ix([p for p in sites if dist(p)<=2]);outer=ix([p for p in sites if dist(p)==2]);z=np.repeat([p[2] for p in sites],2)
records=[]
for b,s,phi,flux in [(1/8,.25,.2,pi/2),(.05,1.,-.4,pi/2),(.02,4.,.7,.51),(.005,128.,-.3,0.)]:
    M=8+4096/b;delta=b/256;m=.25/b-b
    V=s*rng.normal(size=N)
    for p,center in zip(core,[2+b,2+m,2+b]):V[ids[p]]=center+rng.uniform(-delta,delta)
    for p in sites:
        if 0<dist(p)<=2:V[ids[p]]=M+rng.uniform(0,1)
    H=np.zeros((2*N,2*N),complex)
    for p,i in ids.items():
        A=slice(2*i,2*i+2);H[A,A]=V[i]*np.eye(2)-2*sz
        for j in range(3):
            q=tuple(x+(k==j) for k,x in enumerate(p))
            if q not in ids:continue
            B=slice(2*ids[q],2*ids[q]+2);T=hops[j]*np.exp(1j*(flux*p[0]*(j==1)+phi*(j==2)));H[A,B]=T;H[B,A]=T.conj().T
    K=1j*H*(z[None,:]-z[:,None]); Ec,Uc=eigh(H[np.ix_(cl,cl)]);E,U=eigh(H);gs=[];errs=[];resids=[];distances=[];evals=[]
    for sign in [-1,1]:
        ixE=np.flatnonzero(abs(Ec-sign*b)<=b/32);assert len(ixE)==1
        j=ixE[0];g=np.zeros(2*N,complex);g[cl]=Uc[:,j];gs.append(g);evals.append(float(Ec[j]))
        f=np.zeros(2*N,complex);co=np.array([1/sqrt(2),-sqrt(2)*b/.5,1/sqrt(2)])/(sqrt(1+8*b*b)) if sign<0 else np.array([1/sqrt(2),0,-1/sqrt(2)])
        for l,p in enumerate(core):f[2*ids[p]]=co[l]*np.exp(-1j*l*phi)
        d=np.linalg.norm(g*np.exp(-1j*np.angle(np.vdot(f,g)))-f);distances.append(float(d));assert d<1/64+1e-8
        # Compute exterior residual without large onsite cancellation.
        outside=np.setdiff1d(np.arange(2*N),cl);r=np.linalg.norm(H[np.ix_(outside,cl)]@g[cl]);resids.append(float(r));assert r<=125*b*b/4096**2+1e-12
        P=U[:,abs(E-sign*b)<=b/4];q=P@(P.conj().T@g);err=np.linalg.norm(q-g);errs.append(float(err));assert err<=(r+np.linalg.norm(H[np.ix_(cl,cl)]@g[cl]-Ec[j]*g[cl]))/(7*b/32)+2e-8
    gm,gp=gs;qm=U[:,abs(E+b)<=b/4];qp=U[:,abs(E-b)<=b/4];bare=abs(np.vdot(gp,K@gm));projected=abs(np.vdot(qp@(qp.conj().T@gp),K@(qm@(qm.conj().T@gm))));assert bare>1.6*b and projected>b
    lp=3*log(2*delta/(s*sqrt(2*pi)))-sum((abs(c)+delta)**2/(2*s*s) for c in [2+b,2+m,2+b])+48*(-log(s*sqrt(2*pi))-(M+1)**2/(2*s*s))
    records.append(dict(b=b,s=s,energies=evals,core_errors=distances,exterior_residuals=resids,projection_errors=errs,current_over_b=float(projected/b),log_probability_lower=lp))
    print(b,projected/b,distances,resids,flush=True)
(root/'data/r25_double_shell.json').write_text(json.dumps(dict(scope='Forced configurations; floating-point consistency tests only, not event sampling or dc simulation.',shell_counts=[14,34],records=records),indent=2)+'\n')
