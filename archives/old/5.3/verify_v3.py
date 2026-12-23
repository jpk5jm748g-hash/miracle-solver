"""V3 exact algebra, analytic enclosures, and independent published dispersion-data audit.
No numerical continuum eigenvectors, DNS, or helium many-body simulation are asserted.
"""
from pathlib import Path
import hashlib, json, math, csv
from fractions import Fraction as Q
import numpy as np
import sympy as s
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent

def conv(a,b):
    c={}
    for k,v in a.items():
        for l,w in b.items(): c[k+l]=c.get(k+l,0)+v*w
    return {k:s.expand(v) for k,v in c.items()}
def conj(a): return {-k:s.conjugate(v) for k,v in a.items()}
def flux(p):
    q=conv(p,conj(p));q[0]-=1
    B=conv(q,p); F={k:B.get(k,0)+k*k*p.get(k,0) for k in B.keys()|p.keys()}
    pt={k:-s.I*v for k,v in F.items()}; d1=conv(pt,conj(p));d2=conv(p,conj(pt))
    return {k:int(s.simplify(2*k*k*s.im(s.conjugate(p.get(k,0))*B.get(k,0))+s.re(s.conjugate(q.get(k,0))*(d1.get(k,0)+d2.get(k,0))))) for k in sorted(q.keys()|p.keys())}
p={0:1,1:1,2:s.I}; t=flux(p); t2=flux(conj(p));assert sum(t.values())==sum(t2.values())==0
assert -sum(v for k,v in t.items() if abs(k)<=1)==-8
assert -sum(v for k,v in t2.items() if abs(k)<=1)==8
# Analytic trial profile and rational spectral brackets.
r,c=s.symbols('r c',positive=True); f=r/s.sqrt(r*r+c)
res=s.factor((-s.diff(f,r,2)-s.diff(f,r)/r+f/r**2+(f*f-1)*f)/f)
assert s.simplify(res-(4*c-c*c+(1-c)*r*r)/(r*r+c)**2)==0
x=s.symbols('x',positive=True); w=x**3*(1-x*x); den=s.integrate(x*w*w,(x,0,1))
assert [s.integrate(x*s.diff(w,x)**2+l*l*w*w/x,(x,0,1))/den for l in (1,3)]==[32,48]
# For m=-2, k=0, trial (w,-t*w), t=1-8/R. All rational arithmetic.
bounds=[]
for R in (20,40,80):
    t0=1-Q(8,R); low=Q(4,R*R); high=(Q(32,R*R)+Q(48,R*R)*t0*t0+(1-t0)**2)/(1-t0*t0)
    assert 0<low<high
    bounds.append(dict(R=R,acoustic_sector_low=str(low),acoustic_sector_high=str(high),low=float(low),high=float(high)))
# Six-row public data: exact byte reconstruction from published CSV, verified against Zenodo MD5.
raw=(P/'fig1_dispersion.csv').read_bytes(); assert hashlib.md5(raw).hexdigest()=='a3eea428319812b1028a5fefc79eedc7'
a=np.genfromtxt(P/'fig1_dispersion.csv',delimiter=',',names=True)
k=a['wavenumber'];om=a['omega'];lo=k-a['xerrlist_lower'];hi=k+a['xerrlist_upper'];kap=9.97e-8
C=om/(kap*k*k); Cmin=om/(kap*hi*hi); Cmax=om/(kap*lo*lo)
Clow=float(max(Cmin));Chigh=float(min(Cmax));assert Clow<=.56<=Chigh
Clsq=float(np.dot(k*k,om)/(kap*np.dot(k*k,k*k)))
assert np.min(4*np.pi*om/(kap*hi**2))>.5
ell=lambda q:np.exp(-4*np.pi*om/(kap*q*q))/q
elo=ell(lo);ehi=ell(hi); ec=ell(k)
ell_min=float(max(elo));ell_max=float(min(ehi));assert ell_min<ell_max
rows=[]
for i in range(len(k)):
    rows.append(dict(k_m_inv=k[i],omega_rad_s=om[i],C_center=C[i],C_low=Cmin[i],C_high=Cmax[i],a_eff_center_m=ec[i],a_eff_low_m=elo[i],a_eff_high_m=ehi[i]))
with (P/'dispersion_v3.csv').open('w',newline='') as fp:
    wr=csv.DictWriter(fp,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
xx=np.linspace(min(lo)*.9,max(hi)*1.1,300)
fig,ax=plt.subplots(figsize=(6.4,4.1));ax.errorbar(k/1e4,om,xerr=[a['xerrlist_lower']/1e4,a['xerrlist_upper']/1e4],fmt='o',capsize=3,label='Minowa et al. (2024 dataset)')
ax.plot(xx/1e4,.56*kap*xx**2,label='Published quadratic coefficient C = 0.56');ax.plot(xx/1e4,kap*xx**2/(4*np.pi)*np.log(1/(1e-10*xx)),ls='--',label='Bare leading log, a = 1 Å')
ax.set(xlabel=r'Wavenumber ($10^4$ m$^{-1}$)',ylabel=r'Angular frequency (rad s$^{-1}$)');ax.grid(alpha=.18);ax.legend(fontsize=8,loc='upper left');fig.tight_layout();fig.savefig(P/'dispersion_v3.pdf');plt.close(fig)
result=dict(flux=t,reverse_flux=t2,core_limit_lower=2.5*math.log(1.25)-.5,core_limit_upper=.75-.5*math.log(2),continuum_brackets=bounds,experimental=dict(C_lsq_unweighted_omega=Clsq,C_intersection=[Clow,Chigh],a_eff_intersection_m=[ell_min,ell_max],data_md5=hashlib.md5(raw).hexdigest(),points=len(k)))
(P/'results_v3.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
