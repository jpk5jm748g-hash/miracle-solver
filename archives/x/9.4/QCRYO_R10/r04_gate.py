#!/usr/bin/env python3
"""Rational rotor spectral certificates, parity-preserving CZ, and numerical phase calibration."""
import json, math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.linalg import eigh_tridiagonal,eigh
from scipy.integrate import simpson,solve_ivp
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;EC=F('.22311025');EJ=F('15.34756270');c=F('.8292431492647234');N=64;n=np.arange(-N,N+1)
# Parity sector tridiagonal Sturm counts, exact rational pivots. The first even off-diagonal square is 2*(EJ/2)^2.
def count(p,x):
 ns=range(p,N+1);v=None;cnt=0
 for j in ns:
  v=4*EC*j*j-x if v is None else 4*EC*j*j-x-(EJ/2)**2*(2 if p==0 and j==1 else 1)/v
  assert v!=0;cnt+=v<0
 return cnt
# Q tail lower bound and Schur form. Counts at x bracket by counts of P at x and x+delta.
cut=F(25);tail=4*EC*(N+1)**2-EJ;delta=(EJ/2)**2/(tail-cut)
assert tail>cut
# second parity eigenvalue > specified threshold, via count of P at x+delta <=1.
assert count(0,F('-3.06')+delta)==1 and count(1,F('1.415')+delta)==1
# Verify ground eigenvectors in full charge space using rational residual, including cutoff boundary.
E,U=eigh_tridiagonal(4*float(EC)*n*n,np.full(2*N,-float(EJ)/2),select='i',select_range=(0,15));C=(np.eye(len(n),k=1)+np.eye(len(n),k=-1))/2
records=[]
for p in [0,1]:
 v0=(U[:,p]+(-1)**p*U[::-1,p])/2;v0/=np.linalg.norm(v0);v=[F(f'{x:.17g}') for x in v0];ev=F(f'{E[p]:.16g}');assert all(v[i]==(-1)**p*v[-1-i] for i in range(len(v)))
 v=[F(0)]+v+[F(0)];m=len(v);norm=sum(x*x for x in v)
 r=[];cv=[]
 for i in range(m):
  x=v[i];cx=((v[i-1] if i>0 else F(0))+(v[i+1] if i+1<m else F(0)))/2
  r.append((4*EC*(i-N-1)**2-ev)*x-EJ*cx);cv.append(cx)
 assert sum(x*x for x in r)<norm*F('1e-20') # residual below 1e-10 GHz
 assert count(p,ev+F('.1')+delta)==1 and count(p,ev-F('.1'))==0
 # Gap to all excited states >9.2 GHz; normalized trial eigenvector error <2e-11.
 assert (F('-3.06') if p==0 else F('1.415'))-ev-F('1e-10')>F('9.2')
 vbound=F('.145') if p==0 else F('.216');assert sum((x-c*y)**2 for x,y in zip(cv,v))<norm*(vbound-F('1e-9'))**2
 expectation=sum(x*y for x,y in zip(cv,v))/norm;records.append(dict(parity=p,energy_GHz=float(ev),residual_GHz=math.sqrt(float(sum(x*x for x in r)/norm)),cos_expectation=float(expectation),cos_expectation_exact_trial=str(expectation),norm_bound=float(vbound)))
# Exact rational expectation interval, generous allowance covers trial eigenvector error.
ce=[F(x['cos_expectation_exact_trial']) for x in records];diff=ce[0]-ce[1];assert F('.1708')<diff-F('1e-9')<diff+F('1e-9')<F('.1711');assert max(abs(x-c)+F('1e-9') for x in ce)<F('.0856')
# Bound exact adiabatic conditional phase using first order + Schur remainder.
# Independent exact rational checks of the reported rounded analytical inequalities.
la=F('.46');vN=(1+c)**2;vP=1-c*c;gB=F('9.2')-la*(vN+vP);v00=F('.216')**2;vG=v00*(1+F('1.415')*la*vN/gB);piU=F('3.14159265358979323846264338327950289');rem_ratio=3*80*la**2*v00**2/gB
assert F('.40')*F('.1711')**2*80+rem_ratio<1
assert la*F('.1708')**2*80-rem_ratio>1
ad_upper=9*piU*la**2*vN*vG/(4*80*gB**3)+2*la*vG/(80*gB**2)
shift_upper=la*F('.1711')*F('.0856')+2*la**2*v00**2/gB
assert ad_upper<F('2.2e-5') and shift_upper<F('.00686')
T=80.;amax=.46;gap0=9.2;vn=(1+float(c))**2;vp=1-float(c)**2;v0=.216**2;gap=gap0-amax*(vn+vp);base=gap0-amax*(vn+vp)
# integrated bound sum 4 sectors, sin^4 integral = 3T/8, angular GHz units.
phase_rem=2*np.pi*4*amax**2*v0**2/base*3*T/8
assert 2*np.pi*.40*(.1711**2)*T/2+phase_rem<np.pi
assert 2*np.pi*.46*(.1708**2)*T/2-phase_rem>np.pi
# Ground-state coupling bound via spectral residual and distance to excited spectrum.
vg=v0*(1+np.sqrt(2)*amax*vn/base);D=2*np.pi*gap;A=2*np.pi*amax*vn;B=2*np.pi*amax*vg
# integral |f'|^2 = pi^2/(2T), integral |f''| = 4pi/T.
adiab=9*A*B*np.pi**2/(2*T*D**3)+B*4*np.pi/(T*D**2)
shift=amax*.1711*.0856+2*amax**2*v0**2/base
# finite numerical phase calibration and dynamics independently at 8 and 12 local energy levels.
E=E-E[0];Ct=U.T@C@U;answers=[]
for K in [8,12]:
 h=[];vs=[];C0=Ct[:K,:K]-float(c)*np.eye(K)
 for p,q in [(0,0),(0,1),(1,0),(1,1)]:
  I=np.arange(p,K,2);J=np.arange(q,K,2);h.append((E[I,None]+E[None,J]).ravel());vs.append(-np.kron(C0[np.ix_(I,I)],C0[np.ix_(J,J)]))
 ts=np.linspace(0,T,201);sh=np.sin(np.pi*ts/T)**2
 def energies(lam):return np.array([[eigh(np.diag(H)+lam*a*V,subset_by_index=[0,0],eigvals_only=True)[0] for H,V in zip(h,vs)] for a in sh])
 def phase(lam):
  M=energies(lam);return 2*np.pi*simpson(M[:,3]-M[:,2]-M[:,1]+M[:,0],x=ts)
 lam=brentq(lambda l:phase(l)+np.pi,.40,.46,xtol=1e-13);aa=[];leak=[]
 for H,V in zip(h,vs):
  H=H-H[0];x=np.eye(len(H),dtype=complex)[:,0];sol=solve_ivp(lambda t,y:-2j*np.pi*(H*y+lam*np.sin(np.pi*t/T)**2*(V@y)),(0,T),x,rtol=2e-10,atol=2e-12,method='DOP853');assert sol.success;y=sol.y[:,-1];aa.append(y[0]);leak.append(float(np.linalg.norm(y[1:])**2))
 answers.append(dict(levels=K,lambda_GHz=lam,phase_error_rad=abs(np.angle(-aa[3]*aa[0]/(aa[1]*aa[2]))),max_leakage=max(leak)))
out=dict(spectral=records,tail_lower_GHz=float(tail),schur_shift_GHz=float(delta),gap_lower_GHz=gap0,cos_diff_bounds=[.1708,.1711],coupling_bracket_GHz=[.40,.46],phase_remainder_bound_rad=phase_rem,gate_ns=T,exact_rational_adiabatic_upper=str(ad_upper),exact_rational_shift_upper_GHz=str(shift_upper),adiabatic_isometry_bound=adiab,transition_shift_upper_MHz=shift*1000,numeric=answers)
(P/'r04_gate.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
