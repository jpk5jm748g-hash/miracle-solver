#!/usr/bin/env python3
"""Exact/interval numerical contracts: fragment thresholds, adiabatic survival,
finite periodic-array moments, and exact finite-horizon Markov readout optimization."""
from fractions import Fraction as F
from mpmath import iv
from functools import lru_cache
from pathlib import Path
import json
iv.dps=45;I=iv.mpf;D=Path(__file__).resolve().parents[1]/'data'
M=F('1836.15267343');mu=M/(M+1);h2th=-mu
# H- clamped two-hydrogenic projector comparison
q=F(15,16)**2;de=F(3,8);v=F(1,6);hm=-1+de*v*q/(de+v);assert sum(F(6**j,1) / __import__('math').factorial(j) for j in range(21))>400;assert hm>F('-.9')
h2U=F('-1.09957925641595');h3U=F('-1.19865984066594');h3chan=-F(2,3)-mu/2;assert h2U<h2th and h3U<h3chan
fdata=dict(mass=str(M),reduced_mass=float(mu),Hminus_lower_exact=str(hm),H2_threshold_exact=str(h2th),H2_threshold=float(h2th),H2_trial_upper=float(h2U),H2_binding_lower_Eh=float(h2th-h2U),H2_binding_lower_eV=float((h2th-h2U)*F('27.211386245988')),H3_H2plus_H_channel_lower=float(h3chan),H3_trial_upper=float(h3U),H3_separation_from_channel_lower_Eh=float(h3chan-h3U))
# Isolated parity-preserving fixed-nucleus ground branch. C = 4 int h2/g^2 +31 int h1^2/g^3.
# h1=|v'|, h2=|v''| with sin^2 pulse; endpoints v'=0.
T=I('1990.3788741459691')/I('.024188843265857');delta=I('.1030499');ad=[]
for us in ['.001','.005','.01','.02']:
 u=I(us);g=delta-u;C=16*iv.pi*u/g**2+31*iv.pi**2*u*u/(2*g**3);err=(C/T)**2;ad.append(dict(u_Eh=us,gap_lower=str(g),norm_error_upper=str((C/T).b),leak_upper=str(err.b),leak_display=float(err.b)))
# Mobile molecule: for single-hump positive bounded pulse, energy increment <= u.
# exact threshold and trial upper imply gap to dissociation; not a bound on excitation.
mobile=[dict(amplitude_Eh=u,escape_upper=float(F(u)/(h2th-h2U))) for u in ['.02','.001','.0001','.0000001']]
# Finite cubic minimal-image lattice, static pair multiplication only.
# |D^k 1/r| mixed norms bounded by 1,1,2,24,204 for k=0..4.
# coefficients q^2,2qd,2d^2+2qQa^2,24dQa^2,51Q^2a^4.
N=10**12;L=10000;n=L//2;a=I('2e-9');Q=I(10);pitch=I('.001');h=pitch-2*a;ke_e2=I('2.308e-28');time=I('2e-12');hb=I('1.0545e-34');pref=ke_e2*time*N/(2*hb)
# Overcount outer shell. Outward arithmetic for finite sums; units q in e, d in e*m.
S=[]
for k in range(1,6):S.append(sum(I(24*j*j+2)/j**k for j in range(1,n+1))/h**k)
def cross(q,d):return pref*(q*q*S[0]+2*q*d*S[1]+(2*d*d+2*q*Q*a*a)*S[2]+24*d*Q*a*a*S[3]+51*Q*Q*a**4*S[4])
# Allocate half error to each residual (including all mixed terms by simultaneously testing).
lo=I(0);qmax=I('1e-12');dmax=I('1e-14')
# safe sufficient examples by scanning decades; actual bound includes cross terms.
array=[]
for q0,d0 in [('0','0'),('1e-10','0'),('0','1e-15'),('1e-10','1e-15'),('1e-9','1e-14'),('1','0')]:
 val=cross(I(q0),I(d0));array.append(dict(q_e=q0,d_e_m=d0,norm_upper=str(val.b),display=float(val.b)))
# choose max same factor scaling q=10^-k e and d=a*q, then refine grid.
choices=[]
for j in range(1,401):
 q=I(j)/10**14;d=I('2e-9')*q;v0=cross(q,d)
 if v0.b<I('1e-6'):choices.append((j,str(v0.b)))
# independent dipole/charge budgets with q/d fixed zero, and jointly at chosen values
budget=[]
for exponent in range(-16,-2):
 q=I(10)**exponent;v0=cross(q,I(0))
 if v0.b<I('1e-6'):budget.append(('q',exponent,float(v0.b)))
for exponent in range(-25,-9):
 d=I(10)**exponent;v0=cross(I(0),d)
 if v0.b<I('1e-6'):budget.append(('d',exponent,float(v0.b)))
# Finite POMDP: hidden good probability b, conditional independent error f, post-read damage d.
# Start with paid preparation, permit terminal reject, accept, retry, or read. State has remaining attempts, reads.
p=F('0.99');f=F('.01');damage=F('.00001');Cprep=F(1);Cread=F('.02');Creset=F('.2');R=7;K=4
pol=[]
for lam0 in [10,100,1000,10000,100000,1000000]:
 lam=F(lam0)
 @lru_cache(None)
 def V(b,k,r):
  opts=[(F(0),1-b,'accept'),(F(0),F(1),'reject')]
  if k>1:
   c,e,_=V(p,k-1,R);opts.append((Creset+Cprep+c,e,'retry'))
  if r>0:
   py=b*(1-f)+(1-b)*f;bg=b*(1-f)/py;bn=b*f/(1-py)
   c1,e1,_=V(bg*(1-damage),k,r-1);c0,e0,_=V(bn*(1-damage),k,r-1)
   opts.append((Cread+py*c1+(1-py)*c0,py*e1+(1-py)*e0,'read'))
  return min(opts,key=lambda x:(x[0]+lam*x[1],x[1],x[2]))
 c,e,action=V(p,K,R);c+=Cprep;pol.append(dict(lambda_penalty=lam0,cost=float(c),failure=float(e),first_action=action,states=V.cache_info().currsize,cost_exact=str(c),failure_exact=str(e)))
# Exact optimum desired cavity emission for a lossy two-state resonant model.
cavity=[]
for x in ['.1','.01','.001','.000001']:
 gamma=F(x);eta=4/(2+gamma)**2;cavity.append(dict(gamma_over_g=x,kappa_over_g=2,yield_exact=str(eta),yield_probability=float(eta)))
out=dict(cavity=cavity,fragment=fdata,adiabatic=ad,mobile_escape=mobile,array=array,array_axis_budget=budget,array_joint_small_grid_last=choices[-1] if choices else None,optimal_policy=pol,scope='Nonrelativistic model, bounded scalar drive not a calibrated electric field, static finite array, synthetic Markov readout costs; exact rational and outward interval calculations.')
(D/'v9_contracts.json').write_text(json.dumps(out,indent=2));print(json.dumps({**out,'optimal_policy':[{k:v for k,v in r.items() if not k.endswith('_exact')} for r in pol]},indent=2))
