#!/usr/bin/env python3
"""V6 finite-dimensional and analytic regressions, not a dc simulation."""
from pathlib import Path
import contextlib, io, json, runpy
import numpy as np
from scipy.linalg import eigh, expm
from scipy.integrate import quad
root=Path(__file__).resolve().parent
with contextlib.redirect_stdout(io.StringIO()):
    b=runpy.run_path(str(root/'verify_transport.py'))
h,j,k,V,DIM=(b[x] for x in ['h','j','k','N_SITE','DIM'])
en,P=eigh(h); je=P.conj().T@j@P; ke=P.conj().T@k@P
w=en[None,:]-en[:,None]; j2=abs(je)**2/V
nz=abs(w)>1e-10
B=4*float(b['T_HOP']); ustar=1/(144*np.e**3); bstar=np.log1p(ustar)/(np.e*B); rstar=1/(4*np.e)
kp=np.e*rstar/(1-rstar); assert kp<0.5
# Compare signed optical characteristic function with integrated retarded commutator.
# All expressions include the static zero-frequency completion.
records=[]
s=0.37
tr_derivative=-float(np.sum(w*np.sin(w*s)*j2)/DIM)
for beta in [1.3,0.01,bstar,bstar/4,bstar/16]:
    p=np.exp(-beta*(en-en[0])); p/=sum(p)
    gap=np.where(nz,w,1.)
    pdiff=p[:,None]*(-np.expm1(-beta*w))
    lm=np.where(nz,pdiff/(beta*gap),p[:,None]); mu=lm*j2
    kval=float(np.sum(p*np.real(np.diag(ke)))/V)
    delta=kval-beta*mu.sum()
    full_cos=float(beta*np.sum(mu*np.cos(w*s))+delta)
    G=lambda t: -float(np.sum(pdiff*j2*np.sin(w*t)))
    integral=quad(G,0,s,epsabs=1e-13,epsrel=1e-11)[0]
    assert abs(full_cos-kval-integral)<2e-12
    row={'beta':beta,'static_ward':float(delta),'k_over_beta':kval/beta,
         'retarded_identity_abs_residual':abs(full_cos-kval-integral),
         'G_over_beta':G(s)/beta,'tracial_derivative':tr_derivative}
    if beta<=bstar:
        ward_bound=2*np.exp(-V)/beta
        assert abs(delta)<=ward_bound
        row['ward_bound']=ward_bound
    records.append(row)
assert abs(records[-1]['G_over_beta']-tr_derivative)<2e-5
assert abs(records[-1]['k_over_beta']-1)<2e-5
# Test the pure-gauge bond subset in a spin-twisted graph, including complex A.
# Remove wrap seam so the scalar link phases can be gauged away.
# Build a two-site one-particle example with noncommuting internal hopping matrix.
A=.23+.17j
S=np.array([[0,1],[1,0]],complex)
H0=np.diag([0.9,0.9,-1.2,-1.2]).astype(complex)
h0=H0.copy(); h0[2:,:2]=-S; h0[:2,2:]=-S
ha=H0.copy(); ha[2:,:2]=-np.exp(1j*A)*S; ha[:2,2:]=-np.exp(-1j*A)*S
D=np.diag([1,1,np.exp(1j*A),np.exp(1j*A)])
gauge=float(np.max(abs(ha-D@h0@np.linalg.inv(D))))
trace_err=float(abs(np.trace(expm(-.7*ha))-np.trace(expm(-.7*h0))))
assert gauge<1e-13 and trace_err<1e-12
# Check V6 integrated-window bound on a genuinely atomic, even finite measure:
# mass at +/- 1/n of d*(1/n-1/(n+1)); F(r) differs from 2 d r by <= 2 d r^2.
# The exact series is evaluated with a controlled tail bound, not replaced by density.
d=.7; alpha=.5; r0=1.; H=2*d; N=200000
n=np.arange(1,N+1,dtype=float); nodes=1/n; weights=2*d/(n*(n+1))
rs=[.96,.49,.099,.025,.0061]
window=[]
for r in rs:
    F=2*d/max(1,int(np.ceil(1/r)))
    assert abs(F-2*d*r)<=H*r**(1+alpha)+1e-14
    window.append({'r':r,'mass':F,'window_slope':F/(2*r)})
abel=[]
for eta in [.1,.02,.005,.001]:
    A_N=float(np.sum(weights*eta/(eta**2+nodes**2)))
    omitted=2*d/(N+1)/eta
    # Certified exact positive tail between zero and omitted.
    bound=np.pi*(1+alpha)*H/(2*np.cos(np.pi*alpha/2))*eta**alpha+eta*(2*d/r0**2+4*d/r0)
    worst=max(abs(A_N-np.pi*d),abs(A_N+omitted-np.pi*d))
    assert worst<=bound
    abel.append({'eta':eta,'A_lower':A_N,'A_upper':A_N+omitted,'target':np.pi*d,'theorem_error_bound':bound})
# Independently verify the beta-integral constant.
val=quad(lambda x:2*x**(2+alpha)/(1+x*x)**2,0,np.inf,epsabs=1e-10)[0]
exact=np.pi*(1+alpha)/(2*np.cos(np.pi*alpha/2)); assert abs(val-exact)<1e-9
out={'scope':'Finite ring algebra, complex pure-gauge identity, cluster-majorant arithmetic, and abstract atomic-window check; no infinite-volume numerical dc inference.',
     'beta_star_t1_1':bstar,'T_threshold':1/bstar,'KP_site_sum_bound':kp,'finite_ring':records,
     'pure_gauge_matrix_residual':gauge,'pure_gauge_trace_residual':trace_err,
     'atomic_integrated_window':window,'atomic_Abel_bounds':abel,'beta_integral_residual':abs(val-exact),
     'verified':'PASS'}
(root/'verified_v6_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
