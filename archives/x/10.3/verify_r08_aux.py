#!/usr/bin/env python3
"""Finite-block Gaussian memory bounds and ideal thermal transport channel counts."""
from fractions import Fraction as F
from math import comb, ceil
from pathlib import Path
import json, sympy as s
P=Path(__file__).resolve().parent
R=s.Rational;I=s.I;x=s.symbols('x',real=True)
# R07 passive colored stationary model, exact all-band maximum bound by Bernstein.
u,v=R('.640003'),R('64.070732');ks=[R('.001'),R('.1'),R('.0001')];Bs=[10,100,1];ws=[u,v,0];X=R('.005');gl=R('.15')**2;gr=R('1.5')**2
d=[B-2*I*x for B in Bs];f=[(w/2-I*x)*di+k*B/2 for w,di,k,B in zip(ws,d,ks,Bs)]
DN=f[0]*f[1]*f[2]+gl*f[1]*d[0]*d[2]+gr*f[0]*d[1]*d[2]
sq=lambda q:s.Poly(s.expand(q*s.conjugate(q)),x,domain=s.QQ)
D=sq(DN);N=u*v*gl*gr*sq(s.prod(d))
def bern(p):
    assert all(j%2==0 for (j,),c in p.terms())
    n=p.degree()//2
    return all(sum(p.nth(2*j)*X**(2*j)*R(comb(i,j),comb(n,j)) for j in range(i+1))>=0 for i in range(n+1))
# Rational envelope, conservative grid upper. Can bound >= all points by Bernstein.
lo,hi=0,10**10
while hi-lo>1:
 m=(lo+hi)//2
 if bern(R(m,10**10)*D-N):hi=m
 else:lo=m
assert bern(R(hi,10**10)*D-N);eta_hi=F(hi,10**10)
prev=json.loads((P/'results_r07.json').read_text())['colored_passive'];eta_lo=F(prev['eta_lower_exact']);assert bern(N-R(eta_lo)*D)
# exact rational log bounds, use base-2 range reduction with an atanh-series remainder
from functools import lru_cache
@lru_cache(maxsize=4096)
def unit(q):
 z=(q-1)/(q+1);zz=z*z;p=z;a=F(0)
 for j in range(32):a+=2*p/(2*j+1);p*=zz
 return a,a+2*p/(65*(1-zz))
L2=unit(F(2))
def ln(q):
 k=0
 while q<1:q*=2;k-=1
 while q>2:q/=2;k+=1
 a,b=unit(q)
 return a+min(k*L2[0],k*L2[1]),b+max(k*L2[0],k*L2[1])
def lg(q):
 a,b=ln(q);return min(a/L2[0],a/L2[1]),max(b/L2[0],b/L2[1])
def ent(q):
 if q==0:return F(0),F(0)
 a,b=lg(1+q);c,d=lg(q);return (1+q)*a-q*d,(1+q)*b-q*c
fl=lambda q,d=10**10:float(F((q*d).__floor__(),d));ce=lambda q,d=10**10:float(F((q*d).__ceil__(),d))
cap={}
for direction in ['forward','reverse']:
 n0=F(str(prev[direction+'_noise_upper']));# verify inherited spectrum bound independently
 nb=R('.0000062')
 if direction=='forward': noise=nb*v*(ks[0]*Bs[0]**2*gl*gr*sq(d[1]*d[2])+ks[2]*Bs[2]**2*gr*sq(f[0]*d[1]))
 else: noise=nb*u*(ks[0]*Bs[0]**2*sq(f[1]*f[2]+gr*d[1]*d[2])+ks[2]*Bs[2]**2*gl*sq(f[1]*d[0]))
 assert bern(R(n0)*D-noise)
 qlo=lg(eta_lo/(1-eta_lo))[0]-ent(n0/(1-eta_lo))[1];qhi=lg(eta_hi/(1-eta_hi))[1]
 cap[direction]={'output_noise_cap':float(n0),'per_mode_lower':fl(qlo),'per_mode_upper':ce(qhi),'zero_temperature_lower':fl(lg(eta_lo/(1-eta_lo))[0]),'scope':'band-supported finite matched-output mode blocks, repeated with independent reset; not time-limited gates'}
# Ideal ballistic phonon channel bound: heat per channel <= pi^2 kB^2/(6h)*(Th^2-Tb^2).
# Use exact SI constants and pi upper bound already certified by Machin series in verify_r08.
h=F('6.62607015e-34');kb=F('1.380649e-23');Pheat=F('18.44527e-12');Tb=F('.02');ph=F('3.14159265358980');pl=F('3.14159265358979')
thermal={}
for name,n in [('cold',F('6.2e-6')),('warm_mechanical',F('.1'))]:
 a,b=ln(1+1/n);Tl=h*5*10**9/(kb*b);Th=h*5*10**9/(kb*a);assert Tl>Tb
 Qlo=pl**2*kb**2/(6*h)*(Tl**2-Tb**2);Qhi=ph**2*kb**2/(6*h)*(Th**2-Tb**2)
 Nmin=(Pheat/Qhi).__ceil__(); Nmax=(Pheat/Qlo).__ceil__(); assert Nmin==Nmax
 thermal[name]={'mechanical_bath_occupation':float(n),'temperature_upper_K':ce(Th,10**13),'temperature_lower_K':fl(Tl,10**13),'linear_G_required_upper_W_per_K':float(Pheat/(Tl-Tb)),'ballistic_heat_per_channel_upper_W':float(Qhi),'minimum_ideal_ballistic_channels_for_assigned_heat':Nmin,'heat_budget_W':float(Pheat)}
# Thermal two-node invariant-box witness, assigned lumped conductances (not material predictions).
TE=F('.0200119093268');TM=F('.1000719907956');GE=F('1e-9');GM=F('3e-10');GEM=F('1e-13');PE=F('3e-15')
assert TE<F(str(thermal['cold']['temperature_upper_K'])) and TM<F(str(thermal['warm_mechanical']['temperature_upper_K']))
assert TE==F(str(thermal['cold']['temperature_lower_K'])) and TM==F(str(thermal['warm_mechanical']['temperature_lower_K']))
marginE=GE*(TE-Tb)-GEM*(TM-TE)-PE; marginM=GM*(TM-Tb)+GEM*(TM-TE)-Pheat;assert marginE>0 and marginM>0
two={'T_E_max_K':float(TE),'T_M_max_K':float(TM),'G_E_W_K':float(GE),'G_M_W_K':float(GM),'G_EM_W_K':float(GEM),'P_E_cap_W':float(PE),'P_M_cap_W':float(Pheat),'E_face_margin_W':float(marginE),'M_face_margin_W':float(marginM)}
report={'two_node_thermal_witness':two,'eta_band_lower':float(eta_lo),'eta_band_upper':float(eta_hi),'block_capacity':cap,'thermal':thermal,'scope':'passive finite block channel; ideal independent bosonic ballistic heat links only; no geometry or material solver'}
(P/'results_r08_aux.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
