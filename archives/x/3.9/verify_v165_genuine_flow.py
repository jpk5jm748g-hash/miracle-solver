#!/usr/bin/env python3
"""Numerical interface check for the unmodified 3D pinned-quartic flow at g>0.
Not a claim of microscopic mixing or Fourier conductivity.
"""
import json, numpy as np
n=3; nu=1.15; om=0.92; g=0.41
mesh=np.indices((n,n,n)); beta=1.05 + .16*np.cos(2*np.pi*mesh[0]/n)+.07*np.sin(2*np.pi*mesh[1]/n)
rng=np.random.default_rng(165)
q0=rng.normal(0,.3,size=(n,n,n))
p0=rng.normal(0,.35,size=(n,n,n))

def energy_grad(q,p,beta=None):
    # beta=None computes the original Hamiltonian gradient; weighted beta computes grad B_beta
    w=np.ones_like(q) if beta is None else beta
    Gq=w*nu**2*q
    Gp=w*p
    for axis in range(3):
        d=np.roll(q,-1,axis=axis)-q
        F=om**2*d + g*d**3
        ww=np.ones_like(q) if beta is None else (w+np.roll(w,-1,axis=axis))/2
        WF=ww*F
        Gq += -WF+np.roll(WF,1,axis=axis)
    return Gq,Gp

def H(q,p,weight=None):
    ww=np.ones_like(q) if weight is None else weight
    val=np.sum(ww*(p*p+nu**2*q*q)/2)
    for axis in range(3):
        d=np.roll(q,-1,axis=axis)-q
        wb=np.ones_like(q) if weight is None else (ww+np.roll(ww,-1,axis=axis))/2
        val+=np.sum(wb*(om**2*d*d/2+g*d**4/4))
    return val

def flow(q,p,t,dtmax=.0005):
    m=max(1,int(np.ceil(abs(t)/dtmax))); dt=t/m
    q=q.copy();p=p.copy()
    for _ in range(m):
        Gq,_=energy_grad(q,p)
        p-=dt*Gq/2
        q+=dt*p
        Gq,_=energy_grad(q,p)
        p-=dt*Gq/2
    return q,p

v0=H(q0,p0); B0=H(q0,p0,beta)
q1,p1=flow(q0,p0,.02)
q2,p2=flow(q1,-p1,.02)
energy_error=abs(H(q1,p1)-v0)
reverse_q=np.max(np.abs(q2-q0))
reverse_p=np.max(np.abs(p2+p0))
# Time reversal of beta-field density and exact Hamiltonian Liouville derivative.
qq,pp=energy_grad(q0,p0,beta); GH,_=energy_grad(q0,p0)
Q=np.sum(qq*p0-beta*p0*GH)
t=.002
qp,ppp=flow(q0,p0,t)
qm,pmm=flow(q0,p0,-t)
Q_fd=(H(qp,ppp,beta)-H(qm,pmm,beta))/(2*t)
score_error=abs(Q-Q_fd)
# f_t(Theta z)=f_-t(z) up to the explicit integrator's reversibility error.
# Evaluate the unnormalized log density B(Phi^-t z).
qfr,pfr=flow(q0,-p0,-t)
qp2,pp2=flow(q0,p0,t)
reversal_density_error=abs(H(qfr,pfr,beta)-H(qp2,pp2,beta))
assert energy_error<1e-6,(v0,energy_error)
assert reverse_q<5e-11 and reverse_p<5e-11,(reverse_q,reverse_p)
assert score_error<3e-4,(score_error,Q,Q_fd)
assert reversal_density_error<5e-11,reversal_density_error
results={'status':'PASS','n':3,'sites':27,'quartic_coupling':g,
 'H_initial':v0,'B_initial':B0,'energy_error_at_t_0.02':energy_error,
 'time_reversal_max_q_error':reverse_q,'time_reversal_max_p_error':reverse_p,
 'exact_liouville_Q':Q,'symmetric_difference_Q':Q_fd,'liouville_score_error':score_error,
 'time_reversal_log_density_error':reversal_density_error,
 'scope':'Finite-time numerical interface only; not long-time spectral certification'}
open('/mnt/data/thermal_v165_work/V165_GENUINE_FLOW_VERIFICATION.json','w').write(json.dumps(results,indent=2))
print(json.dumps(results,indent=2))
