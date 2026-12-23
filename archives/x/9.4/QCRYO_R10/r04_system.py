#!/usr/bin/env python3
"""Ideal coax exact-mode numbers, graph scheduling, and robust component allocation."""
import numpy as np,json,math
from pathlib import Path
P=Path(__file__).resolve().parent;old=json.load(open(P/'system_ledger.json'));bus=json.load(open(P/'r04_bus.json'));g=json.load(open(P/'r04_gate.json'))
# Periodic C4 x C4 x C3, edge coloring by direction and parity, triangle gets three colors.
verts=list(np.ndindex(4,4,3));edges=[];slots=[[] for _ in range(7)]
for v in verts:
 for j,n in enumerate([4,4,3]):
  u=list(v);u[j]=(u[j]+1)%n;u=tuple(u);slot=(2*j+v[j]%2) if j<2 else 4+v[j];slots[slot].append((v,u));edges.append(tuple(sorted((v,u))))
assert len(set(edges))==144
for sl in slots:assert len(set(v for e in sl for v in e))==2*len(sl)
# Rigorous within stated static budgets: equal allowance optimizes min edge budget by averaging.
thermal=[]
for x in old['rows']:
 m=np.array(x['robust_margin_W']);thermal.append(dict(cryo=x['cryo'],controller_mW=x['controller_mW'],ports=x['ports'],wall_W_prior=x['wall_W'],feasible_before_coupler=bool(np.min(m)>=0),additional_equal_edge_4K_mW=m[1]*1e3/144,additional_equal_edge_20mK_nW=m[4]*1e9/144,remaining_W=m.tolist()))
# Pair-projected conditional Markov bound: gate transition band <=7.5 MHz; local rates <= 63+74+1 upward and thermal margin; dephasing L=sqrt(1/(2Tphi))*Z.
rate=next(x['ceiling_s_inv'] for x in bus['bounds'] if x['halfband_Hz']==7500000);T=80e-9;deph=1/(2*150e-6);pair_bound=2.2e-5+2*T*(rate+140+deph)
# 3D exact TEM mode of homogeneous PEC annular waveguide. The non-TEM cutoff bound uses weighted Poincare and angular separation.
epsr=2.1;mu0=4*np.pi*1e-7;c0=299792458.;eps0=1/(mu0*c0*c0);b=.25e-3;Z=50.;a=b*np.exp(-2*np.pi*Z/np.sqrt(mu0/(eps0*epsr)));lam=min(1/b**2,(a/b)*(np.pi/(b-a))**2);cut=c0*np.sqrt(lam)/(2*np.pi*np.sqrt(epsr));evan=np.sqrt(lam-(2*np.pi*7.1e9*np.sqrt(epsr)/c0)**2);length=.1
out=dict(graph=dict(shape=[4,4,3],vertices=len(verts),edges=len(edges),slot_edge_counts=[len(s) for s in slots],schedule_ns=7*80.,round_with_readout_ns=7*80+420+159.154943,slots=slots),thermal=thermal,pair_projected_conditional_half_diamond_upper=pair_bound,coax=dict(epsr=epsr,inner_radius_um=a*1e6,outer_radius_um=b*1e6,Z_ohm=Z,cutoff_lower_GHz=cut/1e9,evanescent_decay_exponent_per_10cm=evan*length,delay_ns=length*np.sqrt(epsr)/c0*1e9))
(P/'r04_system.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items() if k!='graph'});print(out['graph']['slot_edge_counts'],out['graph']['round_with_readout_ns'])
