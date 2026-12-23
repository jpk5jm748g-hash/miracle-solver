#!/usr/bin/env python3
"""Exact S3 projector tests; retarded shell bounds and sharp traffic-limited work.
All numeric examples are selected design models; no laboratory calibration.
"""
from fractions import Fraction as F
from itertools import permutations,product
from math import comb
from mpmath import iv
import json
from pathlib import Path
iv.dps=40; I=iv.mpf;D=Path(__file__).resolve().parents[1]/'data'
# spin representation on 8 basis states. Exact rational matrices.
spins=list(product((0,1),repeat=3)); ps=list(permutations(range(3)))
def sign(p):return (-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
def mat(p):return [[int(spins[i]==tuple(spins[j][p[k]] for k in range(3))) for j in range(8)] for i in range(8)]
A=[mat(p) for p in ps];S=[[F(sum(M[i][j] for M in A),6) for j in range(8)] for i in range(8)];X=[[F(sum(sign(p)*M[i][j] for p,M in zip(ps,A)),6) for j in range(8)] for i in range(8)]
def mul(M,N):return [[sum(M[i][k]*N[k][j] for k in range(8)) for j in range(8)] for i in range(8)]
assert mul(S,S)==S and mul(X,X)==X and all(v==0 for row in X for v in row)
assert sum(S[i][i] for i in range(8))==4
# para H2 spin singlet times either third spin: S kills it exactly.
for b in (0,1):
 v=[int(s==(0,1,b))-int(s==(1,0,b)) for s in spins]
 assert all(sum(S[i][j]*v[j] for j in range(8))==0 for i in range(8))
# A1 spatial target annihilated by total antisymmetrizer for any nuclear spin.
# retarded shell quadrupole geometry with source strength from V5 design.
e=I('1.602176634e-19'); mp=I('1.67262192369e-27'); M=3*mp; c=I('299792458'); eps0=I(['8.85418781e-12','8.85418783e-12']); a=I('1e-4'); Om=2*iv.pi*I('1e7'); G=I('.3')*M*Om**2/(2*e)
# Spherical surface current K=(a^2/6) grad_S dot(sigma), exact continuity.
# harmonic plateau after causal turn-on, inner radius <=a/2. Derivation in manuscript.
chi=Om*a/c; err=I(35)/12*G*a*chi**2
U=I(2)/3*iv.pi*eps0*G**2*a**5
sigma=I(5)/2*eps0*G*a; K=I(5)/6*eps0*G*a*a*Om
state_error=4*e/(M*Om**2)*err*(iv.exp(iv.pi)-1)
# Retarded magnetic field in inner half-ball, including Kdot contribution.
B=1/(eps0*c*c)*(4*K+2*a*K*Om/c)
lorentz_E=err+Om*a/4*B
lorentz_state=4*e/(M*Om**2)*lorentz_E*(iv.exp(iv.pi)-1)
assert (a/4+lorentz_state).b<(a/2).a
initial_radius=a/(4*iv.exp(iv.pi));assert (a/4+state_error).b<(a/2).a
# Correlated majority with adversarial unflagged label drift. Event of any drift costs md.
p=F(247731,250000); q=F(1,100); eps=F(1,10**6); M0=10**12
best=None
for m in range(1,62,2):
 b=sum(F(comb(m,k))*q**k*(1-q)**(m-k) for k in range(m//2+1,m+1))
 for k in range(1,51):
  def fail(d):
   h=b+m*d; g=p*(1-h)
   if g<=0:return F(10**30)
   # A drift in an attempt starting from either label may cause false acceptance.
   return M0*(((1-p)*b+m*d)/g+(1-g)**k)
  if fail(F(0))>eps:continue
  lo,hi=0,10**10
  # fixed rational grid with 1e-28 steps
  while hi-lo>1:
   mid=(hi+lo)//2
   if fail(F(mid,10**28))<=eps:lo=mid
   else:hi=mid
  d=F(lo,10**28)
  if best is None or d>best[0]:best=(d,m,k,fail(d),b)
assert best is not None and best[0]>0
# sharp stochastic thermodynamic finite-activity bound. Dimensionless entropy production.
T=I(300); kB=I('8.617333262145e-5'); pi=I('.01'); p1=I('.999999'); dp=p1-pi
DF=kB*T*(p1*iv.ln(p1/pi)+(1-p1)*iv.ln((1-p1)/(1-pi)))
traffic=[]
for A0 in (2,10,100,1000):
 A0=I(A0); assert A0.a>dp.b
 sig=dp*iv.ln((A0+dp)/(A0-dp)); diss=kB*T*sig; eta=DF/(DF+diss)
 traffic.append(dict(activity=str(A0),entropy_min_kB=str(sig),dissipated_energy_min_eV=str(diss),efficiency_upper=str(eta)))
out=dict(spin=dict(A1_dimension=4,A2_dimension=0,E_isotypic_dimension=4,unpolarized_para_weight='1/2',unpolarized_ortho_weight='1/2',para_H2_plus_proton_para_weight='1',ortho_H2_plus_unpolarized_proton_para_weight='1/3'),shell=dict(radius_m=str(a),gradient_V_m2=str(G),omega_a_over_c=str(chi),electrostatic_RF_peak_energy_J=str(U),surface_charge_peak_C_m2=str(sigma),surface_current_bound_A_m=str(K),retarded_field_error_upper_V_m=str(err.b),one_period_state_error_upper_m=str(state_error.b),magnetic_field_upper_T=str(B.b),one_period_Lorentz_state_error_upper_m=str(lorentz_state.b),allowed_initial_scaled_state_radius_m=str(initial_radius.a)),readout=dict(M=M0,reads=best[1],attempts=best[2],per_read_drift_max_grid=str(best[0]),per_read_drift_float=float(best[0]),failure_bound=float(best[3]),grid_step='1e-28',read_error='1/100',p=str(p)),thermodynamics=dict(excess_free_energy_eV=str(DF),traffic=traffic))
(D/'v6_physical.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
