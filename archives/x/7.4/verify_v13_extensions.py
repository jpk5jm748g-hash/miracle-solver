#!/usr/bin/env python3
"""Exact combinatorial checks and finite-matrix regression; not a boson-cutoff proof."""
from pathlib import Path
from math import prod, comb, exp, log1p
from fractions import Fraction as F
import json, sys, platform
import numpy as np
import scipy
from scipy.linalg import eigh
root=Path(__file__).resolve().parent
def rising(n,k): return prod(range(n,n+k))
def falling(n,k): return prod(range(n-k+1,n+1)) if n>=k else 0
count=0
for s in range(1,9):
 for n in range(17):
  for k in range(13):
   assert rising(n+s,k)==sum(comb(k,j)*rising(s+j,k-j)*falling(n,j) for j in range(k+1)); count+=1
# Exact check of induction constants over rational r,a (not sampling a proof).
checks=0
for r in (F(1,10), F(1,2), F(9,10),F(999,1000)):
 for a in (F(0),F(1,100),F(1),F(50)):
  C=max(F(1),2*a/(1-r),2*r/(1-r))
  for s in (1,2,5,16):
   for k in range(1,31):
    rhs=a*s* C**(k-1)*rising(s,k-1)+r**k*sum(comb(k,j)*rising(s+j,k-j)*C**j*rising(s,j) for j in range(k))
    assert rhs<=(1-r**k)*C**k*rising(s,k); checks+=1
# Untruncated decoupled shifted oscillator: exact generating function
# product formula for displaced thermal states; closed-form comparison.
shift=[]
for beta in (.1, .7, 2.):
 for g in (0.,.7,2.):
  omega=1.3; r=exp(-beta*omega/2); C=max(1.,32*(g/omega)**2/(1-r),2*r/(1-r))
  z=1/(2*C); lam=log1p(z); nb=1/np.expm1(beta*omega); alpha=2*g/omega
  # log <(1+z)^N> for each displaced thermal oscillator
  v=-np.log1p(-nb*z)+alpha**2*z/(1-nb*z)
  assert v<=np.log(2)+1e-12
  shift.append({'beta':beta,'g':g,'single_mode_log_mgf':float(v),'bound':float(np.log(2))})
# Finite two-site spinful Holstein model, spin-exchange link, bare cutoff.
c=[]
for i in range(4):
 a=np.zeros((16,16))
 for j in range(16):
  if j>>i&1: a[j^(1<<i),j]=(-1)**((j&((1<<i)-1)).bit_count())
 c.append(a)
ne=[c[2*x].T@c[2*x]+c[2*x+1].T@c[2*x+1] for x in range(2)]
nd=[(c[2*x].T@c[2*x])@(c[2*x+1].T@c[2*x+1]) for x in range(2)]
link=c[3].T@c[0]+c[2].T@c[1]; t=.9; U=2.4; g=.7; w0=1.3; mu=.25; v=[.35,-.71]
rows=[]; errors=[]; masserrors=[]
for cut in (3,4):
 a=np.diag(np.sqrt(np.arange(1,cut)),1); ii=np.eye(cut); bs=[np.kron(a,ii),np.kron(ii,a)]; Ip=np.eye(cut**2); I=np.eye(16)
 hop=np.kron(-t*(link+link.T),Ip); J=np.kron(1j*t*(link-link.T),Ip)
 hs=[]
 for x in range(2):
  hs.append(np.kron(U*nd[x]+(v[x]-mu)*ne[x],Ip)+np.kron(I,w0*bs[x].T@bs[x])+g*np.kron(ne[x],bs[x]+bs[x].T)+hop/2)
 H=hs[0]+hs[1]; Q=1j*(hs[0]@hs[1]-hs[1]@hs[0]); E,V=eigh(H); delta=E[:,None]-E[None,:]
 num=np.kron(I,bs[0].T@bs[0]+bs[1].T@bs[1]); nums=np.diag(num).astype(int)
 for beta in (.2,.91,3.):
  prob=np.exp(-beta*(E-E[0])); prob/=prob.sum(); probs=(abs(V)**2)@prob
  r=exp(-beta*w0/2); C=max(1.,32*(g/w0)**2/(1-r),2*r/(1-r)); z=1/(2*C)
  mgf=float(np.dot(probs,(1+z)**nums)); assert mgf<=4+1e-12
  for k in range(1,5):
   f=float(np.dot(probs,np.array([falling(int(n),k) for n in nums],dtype=float))); assert f<=C**k*rising(2,k)+1e-12
  zz=beta*delta; p1=np.broadcast_to(prob[:,None],zz.shape); p2=np.broadcast_to(prob[None,:],zz.shape); w=np.empty_like(zz); mask=abs(zz)>1e-8
  w[mask]=(p2[mask]-p1[mask])/zz[mask]; w[~mask]=(p2[~mask]+p1[~mask])/2
  for name,cur,pol in [('charge',J,np.kron(ne[1],Ip)),('energy',Q,hs[1]),('mixed',J+.3*Q,np.kron(ne[1],Ip)+.3*hs[1])]:
   # Check open-box polarization identity and direct commutator moment.
   assert np.max(abs(cur-1j*(H@pol-pol@H)))<1e-10
   j=V.T.conj()@cur@V; p=V.T.conj()@pol@V
   mass=np.sum(w*abs(j)**2)/2; pol_mass=np.sum(prob[:,None]*2*(-delta)*abs(p)**2)/(2*beta)
   mer=float(abs(mass-pol_mass)/max(1,abs(mass))); masserrors.append(mer); assert mer<1e-10
   for k in range(1,5):
    direct=np.sum(w*delta**(2*k)*abs(j)**2)/2
    # Actual nested commutator in original matrix basis.
    dcur=cur.copy()
    for _ in range(2*k-1): dcur=H@dcur-dcur@H
    comm=cur@dcur-dcur@cur
    value=float(np.dot(prob,np.diag(V.T.conj()@comm@V).real)/(2*beta))
    err=float(abs(value-direct)/max(1,abs(direct))); errors.append(err); assert err<1e-8
   rows.append({'cut':cut,'beta':beta,'current':name,'collective_mgf':mgf,'mgf_bound':4.,'mass_rel_residual':mer})
result={'scope':'exact finite combinatorial identities and finite oscillator-cutoff regressions only','python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform(),'integer_factorial_identity_checks':count,'rational_induction_checks':checks,'untruncated_displaced_thermal_mgf_examples':shift,'finite_cutoff_cases':rows,'max_nested_moment_relative_residual':max(errors),'max_open_polarization_mass_relative_residual':max(masserrors),'external_solver':False}
(root/'verified_v13_results.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps({k:result[k] for k in ['integer_factorial_identity_checks','rational_induction_checks','max_nested_moment_relative_residual','max_open_polarization_mass_relative_residual']},indent=2))
