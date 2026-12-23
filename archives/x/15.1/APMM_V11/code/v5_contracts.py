#!/usr/bin/env python3
"""Full-space weak-pulse bounds, interval low-frequency Floquet and rational retry policy.
Atomic units for electronic estimate; SI for ideal trap; synthetic detector contracts.
"""
from mpmath import iv
from fractions import Fraction as F
from math import comb,pi,sqrt,log
from pathlib import Path
import json
iv.dps=35; I=iv.mpf;D=Path(__file__).resolve().parents[1]/'data'
R=I('1.4011'); U=I('-1.17355'); K=(2+iv.sqrt(4+U-1/R))**2
omega=I('.28');T=8*iv.pi/omega; a=I('1e-6');B=4*K*(a*T/2)**2
assert B.b<I('1e-7')
# envelope derivative electric-field peak bound in a.u.
Epeak=a*(iv.pi/T+omega)*I('5.14220674763e11')
def matmul(A,B):return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def floquet(q):
 a=I('-.01');N=2048;h=iv.pi/N;P=[[I(1),I(0)],[I(0),I(1)]]
 assert abs(a).b+2*abs(q).b < I(1)
 for k in range(N):
  u=-a+2*q*iv.cos(2*(I(k)+I('.5'))*h);w=h*h*u;v=1+w/2+w*w/24;z=h*(1+w/6);P=matmul([[v,z],[u*z,v]],P)
 err=2*iv.exp(iv.pi)*(4*abs(q)*iv.pi*h/4+N*h**5/120);tr=P[0][0]+P[1][1];encl=tr+I([-err.b,err.b]);assert encl.a>I(-2) and encl.b<I(2)
 return str(encl)
# qM=.3; point particle H3+ mass approximated as 3 proton masses for design example only
M=3*1.67262192369e-27;e=1.602176634e-19;Om=2*pi*1e7;r0=1e-4;G=.3*M*Om**2/(2*e);kap=.01*M*Om**2/(2*e)
# exact rational majority domination, no iid required for conditional bad-bit contract
p=F(247731,250000);q=F(1,100);eps=F(1,10**6);rows=[]
for M0 in (1000,10**6,10**9,10**12):
 best=None
 for m in range(1,62,2):
  b=sum(F(comb(m,k))*q**k*(1-q)**(m-k) for k in range(m//2+1,m+1));g=p*(1-b)
  for K0 in range(1,51):
   err=(1-p)*b/g+(1-g)**K0
   if M0*err<=eps:
    cost=m*K0
    if best is None or cost<best[0]:best=(cost,m,K0,b,err)
 assert best is not None
 cost,m,K0,b,err=best
 rows.append(dict(M=M0,m=m,K=K0,max_readouts_per_cell=cost,majority_error=float(b),all_failure_upper=float(M0*err),all_failure_exact=str(M0*err),detector_contract='each readout bit error <= 1/100 conditional on all history and unchanged actual product label; no unflagged drift'))
# exact numerical examples for binary free-energy inequality; logarithms not certified intervals
T0=300.;kB=8.617333262145e-5
free=[]
for p0 in (.99,.999999,1.):
 pi0=.01;d=p0*log(p0/pi0)+(1-p0)*log((1-p0)/(1-pi0)) if p0<1 else -log(pi0)
 free.append(dict(target_probability=p0,equilibrium_probability=pi0,min_excess_free_energy_eV=kB*T0*d))
out=dict(weak_pulse=dict(kinetic_upper_Eh=str(K),duration_au=str(T),vector_potential_peak_au=str(a),electric_field_upper_V_per_m=str(Epeak),all_excitation_upper=str(B)),floquet=dict(a='-.01',q_plus='.3',q_minus='-.3',trace_enclosures=[floquet(I('.3')),floquet(I('-.3'))],determinant='1 exactly',frequency_Hz=1e7,ideal_point_mass_kg=M,gradient_V_per_m2=G,axial_curvature_V_per_m2=kap,local_radius_m=r0,rf_field_at_radius_upper_V_per_m=G*r0,quadrupole_voltage_scale_V=G*r0*r0/2,rf_field_at_1angstrom_V_per_m=G*1e-10),majority=rows,binary_free_energy=free)
(D/'v5_contracts.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
