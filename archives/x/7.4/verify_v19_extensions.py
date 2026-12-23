#!/usr/bin/env python3
"""Finite numerical regressions; not a simulation of infinite-volume interacting dc."""
from pathlib import Path
import json, platform, math
import numpy as np
import scipy
from scipy.linalg import eigh, null_space
from scipy.integrate import quad
from scipy.special import erf
root=Path(__file__).resolve().parent
# Spinful two-site Hubbard-Holstein, with an exchange link and onsite oscillator cutoffs.
c=[]
for i in range(4):
    a=np.zeros((16,16))
    for j in range(16):
        if j>>i&1: a[j^(1<<i),j]=(-1)**((j&((1<<i)-1)).bit_count())
    c.append(a)
I=np.eye(16); n=[c[2*x].T@c[2*x]+c[2*x+1].T@c[2*x+1] for x in range(2)]
d=[(c[2*x].T@c[2*x])@(c[2*x+1].T@c[2*x+1]) for x in range(2)]
parity=np.diag([(-1)**((i&3).bit_count()) for i in range(16)])
rng=np.random.default_rng(1901); gibbs=[]
for k in range(12):
    cut=1 if k<6 else 3
    t=float(rng.uniform(.05,1.4)); U=float(rng.uniform(-4,8)); g=0. if cut==1 else float(rng.uniform(.1,2.)); w0=float(rng.uniform(.5,2.)); v=rng.normal(0,1,2)
    link=(c[3].T@c[0]+c[2].T@c[1]) if k%2 else (c[2].T@c[0]+c[3].T@c[1])
    a=np.diag(np.sqrt(np.arange(1,cut)),1); ip=np.eye(cut); Ip=np.eye(cut**2)
    bs=[np.kron(a,ip),np.kron(ip,a)]
    K=np.kron(t*(link+link.T),Ip); H=-K.copy(); R=np.kron(parity,Ip)
    for x in range(2):
        H+=np.kron(U*d[x]+v[x]*n[x],Ip)+np.kron(I,w0*bs[x].T@bs[x])+g*np.kron(n[x],bs[x]+bs[x].T)
    Hp=R@H@R; b=float(np.linalg.norm(Hp-H,2)); en,V=eigh(H)
    assert abs(b-4*t)<1e-10
    for beta in [.013,.2,1.,3.]:
        p=np.exp(-beta*(en-en[0])); p/=p.sum(); rho=(V*p)@V.T; rhop=R@rho@R
        delta=float(np.sum(np.abs(np.linalg.eigvalsh(rho-rhop)))/2)
        bd=float(np.tanh(beta*b/2)); ex=float(np.trace(rho@K))
        assert delta<=bd+1e-10 and abs(ex)<=2*t*bd+1e-10
        assert abs(np.trace(rho@K)+np.trace(rhop@K))<1e-10
        gibbs.append(dict(cut=cut,t=t,U=U,g=g,beta=beta,trace_distance=delta,trace_bound=bd,kinetic=ex,bond_bound=2*t*bd,ratio=delta/bd))
# Matrix spectral measure, even but noncommuting weights; construct spectral compression explicitly.
mat=[]; noncomm=[]; masses=[]
for k in range(48):
    ws=rng.uniform(.2,4.,size=4); raw=[(a:=rng.normal(size=(2,2))).T@a+.05*np.eye(2) for _ in ws]
    m=sum(raw); ev,u=eigh(m); inv=(u*ev**(-.5))@u.T
    w=[inv@a@inv for a in raw]
    noncomm.append(float(np.linalg.norm(w[0]@w[1]-w[1]@w[0])))
    E=[]; dd=[]
    for freq,W in zip(ws,w):
        e,uu=eigh(W/2); sqrt=(uu*np.sqrt(e))@uu.T
        E.extend([sqrt,sqrt]); dd.extend([freq,freq,-freq,-freq])
    E=np.vstack(E); D=np.diag(dd); Q=null_space(E.T); F=Q.T@D@E; Dq=Q.T@D@Q
    masses.append(float(np.linalg.norm(F.T@F-sum(f*f*a for f,a in zip(ws,w)))))
    for eta in [.015,.1,.8,4.]:
        B=sum(eta/(eta**2+f*f)*a for f,a in zip(ws,w))
        mem=F.T@np.linalg.solve(eta*np.eye(Dq.shape[0])-1j*Dq,F)
        err=float(np.linalg.norm(np.linalg.inv(B)-eta*np.eye(2)-mem)/max(1.,np.linalg.norm(np.linalg.inv(B))))
        assert err<1e-10
        mat.append(dict(eta=eta,relative_residual=err))
assert max(noncomm)>.001 and max(masses)<1e-10
# Abelian constant: normalized scalar density p/2*|omega|^(p-1) on [-1,1].
# Analytic integrals tested in scaled coordinates; compare the actual eta power.
power=[]
for p in [.3,.5,1.,1.5,1.8]:
    cp=math.pi*p/(2*math.sin(math.pi*p/2)); dual=math.pi*(2-p)/(2*math.sin(math.pi*(2-p)/2))
    # Split [0,infinity) at one, using u=1/x on the upper half.
    val=quad(lambda u:p*u**(p-1)/(1+u*u),0,1,epsabs=1e-12)[0]+quad(lambda u:p*u**(1-p)/(1+u*u),0,1,epsabs=1e-12)[0]
    assert abs(val-cp)/cp<1e-10
    for eta in [.1,.01,.001]:
        tail=quad(lambda u:p*u**(1-p)/(1+u*u),0,eta,epsabs=1e-12)[0]
        scaled=val-tail
        # A=eta^(p-1)*scaled; (1/A-eta)/eta^(1-p)=1/scaled-eta^p.
        memscaled=1/scaled-eta**p
        power.append(dict(p=p,eta=eta,cp=cp,integral=val,scaled_A=scaled,relative_Abelian_error=abs(val-cp)/cp,scaled_memory=memscaled,limiting_memory=1/cp,dual_slope=1/(cp*dual)))
# Finite residual propagation, including nonsymmetric accretive projected kernels.
hydro=[]
for k in range(128):
    a=rng.normal(size=(3,3)); D0=a.T@a
    b=rng.normal(size=(3,3)); K=b.T@b; c0=rng.normal(size=(3,3)); K+=c0-c0.T
    s=float(rng.uniform(.1,5)); I3=np.eye(3); G=np.linalg.inv(s*I3+K); G0=np.linalg.inv(s*I3+D0)
    r=float(np.linalg.norm(K-D0,2)); gerr=float(np.linalg.norm(G-G0,2)); aerr=float(np.linalg.norm(s*I3-s*s*G-s*D0@G0,2))
    assert gerr<=r/(s*s)+1e-11 and aerr<=r+1e-11
    hydro.append(dict(s=s,residual=r,G_error=gerr,A_error=aerr))
# Example of analytic central depletion; not a model-derived spectrum.
# density f(w)=(eps+w^2)*Gaussian / (eps+1), mass one; C(t)=(eps+1-t^2)e^-t^2/2/(eps+1).
notches=[]
for eps in [.5,.1,.01]:
    C=lambda t:(eps+1-t*t)*np.exp(-t*t/2)/(eps+1)
    A0=np.sqrt(np.pi/2)*eps/(eps+1); Gamma=1/A0; q=(eps+3)/(eps+1)
    neg=quad(lambda t:-C(t),np.sqrt(1+eps),np.inf)[0]
    lower=2*np.sqrt(2)/(3*np.sqrt(q))-A0
    assert neg>=lower-1e-11
    for eta in [.1,.3,1.]:
        A=quad(lambda t:np.exp(-eta*t)*C(t),0,np.inf)[0]
        assert neg>=A-A0-1e-11
    notches.append(dict(eps=eps,A0=A0,rate=Gamma,second_moment=q,negative_area=neg,curvature_lower_bound=lower))
result=dict(status='PASS',scope='Finite numerical regressions and explicit mathematical spectra only. No thermodynamic interacting dc, external solver, or rigorous floating-point interval certification.',software=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),gibbs_checks=gibbs,max_trace_bound_ratio=max(x['ratio'] for x in gibbs),matrix_checks=mat,max_matrix_relative_residual=max(x['relative_residual'] for x in mat),max_force_mass_residual=max(masses),max_weight_commutator=max(noncomm),power_checks=power,max_abelian_relative_residual=max(x['relative_Abelian_error'] for x in power),hydro_checks=hydro,notch_checks=notches)
(root/'verified_v19_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if not k.endswith('_checks')},indent=2));print('counts',len(gibbs),len(mat),len(power),len(hydro),len(notches))
