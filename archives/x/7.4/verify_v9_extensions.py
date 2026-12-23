#!/usr/bin/env python3
"""Finite checks for V9. Not a simulation of thermodynamic dc or heat transport."""
from pathlib import Path
import contextlib,io,runpy,json
import numpy as np
from scipy.linalg import eigh, null_space
root=Path(__file__).resolve().parent
# Exact projected-force identity on a small even positive spectral measure.
omega=np.array([-3.,-1.2,-.3,0.,.3,1.2,3.])
w=np.array([.1,.2,.3,.4,.3,.2,.1]);m=w.sum()
e=np.sqrt(w/m);D=np.diag(omega);f=D@e;Q=null_space(e[None,:]);Dq=Q.T@D@Q;lf,Vf=eigh(Dq);fw=np.abs(Vf.T@Q.T@f)**2
assert abs(fw.sum()-np.dot(w,omega**2)/m)<1e-13
force_mass_residual=float(abs(fw.sum()-np.dot(w,omega**2)/m))
force=[]
for eta in (.03,.2,1.,4.):
    A=np.sum(w*eta/(eta**2+omega**2)); M=np.sum(fw*eta/(eta**2+lf**2)); err=abs(m/A-eta-M)
    assert err<1e-12
    force.append({'eta':eta,'reciprocal_residual':float(err)})
# Residual certificate against finite Hubbard Lehmann spectrum, inherited ED.
with contextlib.redirect_stdout(io.StringIO()): b=runpy.run_path(str(root/'verify_transport.py'))
w=b['wJ'];om=b['Delta'];residual=[]
for eta in (.15,.4,1.2):
    B=eta+om**2/eta; u=.93/B
    A=float(np.sum(w/B)); val=float(np.sum(w*(2*u-B*u*u))); err=float(np.sum(w*(1-B*u)**2)/eta)
    assert val<=A+1e-12 and A<=val+err+1e-12
    exact_gap=float(np.sum(w*(1-B*u)**2/B))
    assert abs(A-val-exact_gap)<1e-12
    residual.append({'eta':eta,'lower':val,'exact_finite_A':A,'upper':val+err,'square_completion_residual':abs(A-val-exact_gap)})
# Full Holstein particle-hole covariance checked in a displaced-oscillator cutoff,
# 2 open sites, 2 spin components, a real spin-exchange link. The analytic theorem
# covers untruncated oscillators and even periodic cubes; this is only local regression.
I=np.eye(16);c=[]
for i in range(4):
    a=np.zeros((16,16))
    for k in range(16):
        if k>>i&1: a[k^(1<<i),k]=(-1)**((k&((1<<i)-1)).bit_count())
    c.append(a)
ph=np.zeros((16,16));eps=[1,1,-1,-1]
for k in range(16):
    v=I[:,15].copy()
    for i in range(3,-1,-1):
        if k>>i&1:v=eps[i]*c[i]@v
    ph[:,k]=v
assert np.max(np.abs(ph.T@ph-I))<1e-13
assert max(np.max(np.abs(ph@c[i]@ph.T-eps[i]*c[i].T)) for i in range(4))<1e-13
cut=3; ai=np.diag(np.sqrt(np.arange(1,cut)),1); ii=np.eye(cut);p=np.diag((-1.)**np.arange(cut));p2=np.kron(p,p);bo=[np.kron(ai,ii),np.kron(ii,ai)];Iph=np.eye(cut**2)
P=np.kron(ph,p2); U=2.4;g=.7;omega0=1.3;t=.9;Ep=g*g/omega0;mu=U/2-2*Ep
ne=[c[2*x].T@c[2*x]+c[2*x+1].T@c[2*x+1] for x in range(2)]; nd=[(c[2*x].T@c[2*x])@(c[2*x+1].T@c[2*x+1]) for x in range(2)]
link=c[3].T@c[0]+c[2].T@c[1];hop=np.kron(-t*(link+link.T),Iph);J=np.kron(1j*t*(link-link.T),Iph);N=np.kron(ne[0]+ne[1],Iph)
def model(v):
    h=[]
    for x in range(2):
        h.append(np.kron(U*nd[x]-U/2*ne[x]+v[x]*ne[x]+Ep*I,Iph)+np.kron(I,omega0*bo[x].T@bo[x])+g*np.kron(ne[x]-I,bo[x]+bo[x].T)+hop/2)
    return h[0]+h[1],1j*(h[0]@h[1]-h[1]@h[0])
v=np.array([.35,-.71]);H,JQ=model(v);Hm,JQm=model(-v)
ph_h=float(np.max(np.abs(P@H@P.T-Hm-2*v.sum()*np.eye(len(H)))));ph_j=float(np.max(np.abs(P@J@P.T+J)));ph_q=float(np.max(np.abs(P@JQ@P.T-JQm)))
assert max(ph_h,ph_j,ph_q)<1e-12
# Mixed coefficient for two sign-related disorder samples (not a random estimate).
def km(H,Q,eta,beta=.91):
    en,V=eigh(H);pp=np.exp(-beta*(en-en[0]));pp/=pp.sum(); delta=en[None,:]-en[:,None];z=beta*delta
    ww=np.broadcast_to(pp[:,None],z.shape).copy();mask=np.abs(z)>1e-10;ww[mask]*=-np.expm1(-z[mask])/z[mask]
    j=V.T.conj()@J@V;q=V.T.conj()@Q@V;ker=ww*eta/(eta*eta+delta*delta)/2
    a=np.sum(ker*np.abs(j)**2);c=np.sum(ker*np.abs(q)**2);b=np.sum(ker*(j.conj()*q).real);n=np.sum(pp*np.diag(V.T.conj()@N@V).real)/2
    assert a*c-b*b>=-1e-12
    return float(b),float(n)
ph_rows=[]
for eta in (.2,.7,1.4):
    x,n=km(H,JQ,eta);y,nm=km(Hm,JQm,eta)
    assert abs(x+y)<1e-11 and abs(n+nm-2)<1e-11
    ph_rows.append({'eta':eta,'mixed_response_v':x,'mixed_response_minus_v':y,'pair_sum_residual':abs(x+y),'density_pair_residual':abs(n+nm-2)})
# Algebraic exponents of dependency coloring estimate, not measured constants.
assert abs(3-3*(2/5)-2*(3/10+2/20)-1)<1e-14
out={'scope':'Finite spectral algebra; inherited Hubbard ring residual; two-site displaced oscillator cutoff symmetry. No thermodynamic dc simulation.','force_measure_mass_residual':force_mass_residual,'projected_force':force,'residual_certificate':residual,'particle_hole_operator_residuals':{'H':ph_h,'J':ph_j,'JQ':ph_q},'particle_hole_mixed_response':ph_rows,'concentration_exponent':1.,'status':'PASS'}
(root/'verified_v9_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
