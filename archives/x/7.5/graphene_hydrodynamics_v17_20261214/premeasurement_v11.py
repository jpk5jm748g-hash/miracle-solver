"""V11 reproducibility checks: exact symbolic identities and floating point arithmetic.
No external solver, material data, continuum DC quadrature, or experiment is claimed.
"""
import json, math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
ROOT=Path(__file__).resolve().parent
# Two-atom spectral benchmark: a=(1,2), D=diag(1,4), V=3/2.
# Rank-one formula at z=0, exact rational arithmetic.
V=F(3,2); u=F(1,1)+F(4,4)
H00=1+V; H01=2*V; H11=4+4*V
det=H00*H11-H01**2
inverse_moment=(H11-4*H01+4*H00)/det
assert inverse_moment==u/(1+V*u)
assert V*inverse_moment<1
# Sample actual finite-UV intraband spectral formula at beta=Lambda=1, mu=.3, g=4.
# Integral has an endpoint square root; checks are illustrative, not quadrature certification.
beta=Lam=1.; mu=.3; g=4; Cg=g/(2*np.pi)**2; A=Cg*beta*Lam**2/np.sqrt(3)
rng=np.random.default_rng(20261129)
q=np.r_[np.geomspace(1e-7,.3,400),rng.uniform(.3,1.999,1600)]
E=q*rng.uniform(.01,.499,len(q))
upper=np.maximum(q,2*Lam-E)
x,w=leggauss(64); s=q[:,None]+(upper-q)[:,None]*(x+1)/2
f=lambda x:expit(-beta*(x-mu))
a=f((s-E[:,None])/2)-f((s+E[:,None])/2)+f(-(s+E[:,None])/2)-f(-(s-E[:,None])/2)
S=Cg/2/np.sqrt(q*q-E*E)*(upper-q)/2*np.sum(w*np.sqrt(np.maximum(s*s-q[:,None]**2,0))*a,axis=1)
ratio=q*S/E/A
assert np.max(ratio)<1+1e-7 and np.min(S)>=-1e-14
# Midpoint spectral mesh benchmark with J=.2 and Omega=1.
J=.2; Omega=1.; z=1.
rows=[]
for lam in [.2,.1,.05,.025]:
    N=math.ceil(lam**-3); h=Omega/N; e=lam*lam*z
    om=(np.arange(N)+.5)*h
    val=2*J*h*np.sum(e/(e*e+om*om)); err=abs(val-np.pi*J)
    bd=2*J*(h/e+e/Omega)
    assert err<=bd+1e-13
    rows.append(dict(lam=lam,N=N,mesh_over_lam2=h/lam**2,abel=float(val),error=float(err),upper=float(bd)))
# Fixed h/lambda^2=4: different Abel transforms for different z.
a_ratio=4.; N=20000; h=Omega/N; lam=np.sqrt(h/a_ratio)
scaled=[]
for zz in [.25,.5,1.,2.]:
    e=lam**2*zz; om=(np.arange(N)+.5)*h
    val=2*J*h*np.sum(e/(e*e+om*om)); limit=np.pi*J*np.tanh(np.pi*zz/a_ratio)
    assert abs(val-limit)<=2*J*e/Omega+1e-10
    scaled.append(dict(z=zz,finite=float(val),limit=float(limit)))
# Dirac spinor contact identity and grazing orbital bound; k2/k1=2.
kappa=2.; c0=np.sqrt(1-kappa**-2)
th=np.r_[rng.uniform(-np.pi/2,np.pi/2,10000),np.pi/2-np.geomspace(1e-9,.1,2000)]
ph=np.arcsin(np.sin(th)/kappa)
t=2*np.cos(th)/(np.exp(-1j*th)+np.exp(1j*ph)); rr=t-1
c=np.cos(ph)/np.cos(th)*np.abs(t)**2
cc=np.cos(th)*np.cos(ph)/np.cos((th+ph)/2)**2
assert np.max(np.abs(c-cc))<2e-15
assert np.max(np.abs(np.abs(rr)**2+c-1))<3e-15
assert np.min(c/np.cos(th))>=c0-1e-14
x=np.r_[np.geomspace(1e-9,1,6000),rng.uniform(0,1,6000)]
atten=c0*x*np.floor(2/x)
assert np.min(atten)>=c0-1e-14
chi=np.exp(-c0); k=(1-np.exp(-1))/(1-chi*np.exp(-1))
# Cutoff-independent current inequality: exact local complete-square check.
cx=rng.uniform(1e-8,1,12000); aa=rng.normal(size=12000); jj=rng.normal(size=12000)*cx
ww=1/cx-.5
assert np.max(aa*jj-ww*jj**2-aa**2/(4*ww))<1e-14
# SI unit only; not a computed viscosity.
kB=1.380649e-23; hb=1.054571817e-34; vF=1e6; T=100.
etaunit=hb*(kB*T/(hb*vF))**2
out=dict(scope='analytical theorem checks; exact rationals and illustrative floating point only',rank_one={'V':str(V),'inverse_moment':str(inverse_moment),'V_times_moment':str(V*inverse_moment)},intraband={'samples':len(q),'max_sample_qS_over_EA':float(max(ratio))},mesh=rows,critical_mesh=scaled,contact={'kappa':kappa,'c0':float(c0),'min_sample_T_over_cos':float(np.min(c/np.cos(th))),'max_flux_error':float(np.max(np.abs(np.abs(rr)**2+c-1))),'orbital_samples':len(x),'k_MT0_1':float(k)},SI_unit={'T_K':T,'vF_m_s':vF,'eta_unit_kg_s':etaunit})
(ROOT/'premeasurement_v11.json').write_text(json.dumps(out,indent=2)+'\n')
r='\n'.join(f"{m['lam']:.3f} & {m['N']} & {m['abel']:.8f} & {m['error']:.6g} & {m['upper']:.6g} \\\\" for m in rows)
(ROOT/'v11_results.tex').write_text(r'''\begin{table}[htbp]\centering\small
\caption{V11 finite spectral mesh, $J=0.2$, $\Omega=z=1$, $N=\lceil\lambda^{-3}\rceil$. The Abel values are numerical sums, and the last column is the analytic error bound from Proposition~\ref{prop:v11mesh}.}
\begin{tabular}{rrrrr}\toprule
$\lambda$ & $N$ & Abel transform & Error & Upper bound\\\midrule
'''+r+r'''
\bottomrule\end{tabular}\end{table}
'''+f"The rank-one moment identity was checked exactly: $V\\langle a,H^{{-1}}a\\rangle={V*inverse_moment}$. The maximum sampled normalized low-energy density bound was {max(ratio):.7f} over {len(q):,} evaluations. For $\\kappa=2$ and $MT_0=1$, the orbital contraction bound is {k:.8f}; the sampled Dirac flux identity error is at most {out['contact']['max_flux_error']:.2e}. With $T=100$ K and $v_F=10^6$ m/s, the viscosity unit (not the viscosity) is {etaunit:.8e} kg/s. All samples are ordinary floating point, independent of the analytical proofs.\n")
print(json.dumps(out,indent=2))
