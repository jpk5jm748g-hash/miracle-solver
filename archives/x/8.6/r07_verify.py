"""Independent floating-point diagnostics; no substitution for the rational certificates."""
from pathlib import Path
import json, platform
import numpy as np
from scipy.special import jv
from scipy.linalg import expm
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from r06_wave import form
D=Path(__file__).resolve().parent
C=json.loads((D/'r07_certificate.json').read_text())
# Independent positive angular expansion for the free-space collective rates.
N=32;Re=1.25;h=form(1.0);u,w=leggauss(80);z=Re*np.sqrt(1-u*u)
rate={}
for m in (0,16):
    terms=sum(jv(m+k*N,z)**2 for k in range(-3,4))
    rate[m]=float(N*h*h*np.dot(w,.75*(1-u*u)*terms))
assert C['vacuum_rate_interval'][0]<rate[0]<C['vacuum_rate_interval'][1]
assert rate[16]<C['dark_R_upper']
# Direct vacuum coherent splitting (separate complex Green expression).
l=np.arange(1,N);r=2*Re*np.sin(np.pi*l/N)
K=np.exp(1j*r)/(4*np.pi*r)*(1+1j/r-1/r**2)
split=float(np.dot(1-(-1.)**l,-3*np.pi*K.real)*h*h)
assert C['coherent_vacuum_splitting_interval'][0]<split<C['coherent_vacuum_splitting_interval'][1]
# Independent check of the elementary Fourier coefficient formula at representative lattice lengths.
coefs=[]
for k in (1.,np.sqrt(2.),np.sqrt(3.),2.,np.sqrt(5.),3.,np.sqrt(17.)):
    integ=quad(lambda r:np.cos(r)*np.sin(k*r)/k,0,np.pi,epsabs=1e-13)[0]
    formula=0 if k==1 else (1+np.cos(np.pi*k))/(k*k-1)
    assert abs(integ-formula)<1e-12
    coefs.append(dict(k=float(k),quadrature=integ,formula=float(formula)))
# Compare the exact certified Markov lower bound with numerical propagators at admissible
# endpoint inputs (not a sweep of the true continuum Maxwell solution).
Rlo,Rhi,Dhi=C['R_lower'],C['R_upper'],C['D_upper']; g=1e4;tp=np.pi/(2*g); Ts=1000.
checks=[]
for row in C['rows']:
    c,nr=row['belt'],row['nr'];lo=row['cycle_lower'];miss=row['missed_rate_upper']; vals=[]
    for R in (Rlo,Rhi):
      for Dm in (C['D_lower'],Dhi):
        for dark in (0,C['dark_total_upper']):
          for delta in (0,213):
            G=-np.diag(np.array([R+Dm+nr,dark+nr])/2)-1j*np.diag([delta/2,-delta/2]); U=expm((G-1j*g*np.array([[0,1],[1,0]]))*tp)
            a=(U@np.diag(np.exp(np.diag(G)*Ts))@U)[0,0]
            p=(R-miss)/(R+Dm+nr)*(-np.expm1(-(R+Dm+nr)))
            vals.append(float(p*p*abs(a)**2))
    assert min(vals)+1e-13>=lo
    checks.append(dict(belt=c,nr=nr,lower=lo,min_endpoint_diagnostic=min(vals)))
res=dict(note=__doc__,python=platform.python_version(),numpy=np.__version__,vacuum_bright=rate[0],vacuum_dark=rate[16],vacuum_coherent_splitting=split,periodic_kernel_checks=coefs,cycle_checks=checks,assertions='PASS')
(D/'r07_verification.json').write_text(json.dumps(res,indent=2));print(json.dumps({k:v for k,v in res.items() if k!='cycle_checks'},indent=2));print('cycle corner checks:',len(checks)*16,'PASS')
