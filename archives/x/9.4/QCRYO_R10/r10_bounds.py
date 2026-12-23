#!/usr/bin/env python3
"""Exact candidate moment bounds, instrument/round budgets, finite-transformer conditions.
Physical package data are not synthesized by the arithmetic."""
from pathlib import Path
from fractions import Fraction as F
import numpy as np, math,json,csv,glob
from math import isqrt
P=Path(__file__).resolve().parent
pi_hi=F('3.141592653589794');pi_lo=F('3.141592653589793');T=80;D=100;Vden=10**15

def sqrtup(x,scale=10**18):
 n=(x.numerator*scale**2+x.denominator-1)//x.denominator;k=isqrt(n);return F(k+(k*k<n),scale)
# exact R09 parity representative weights and common-charge energy moments
mom=[]
for p,q in [(1,1),(1,-1),(-1,-1)]:
 f=np.load(P/f'r09_rational_{p}_{q}.npz');n,m=int(f['n']),int(f['m'])
 lab=[(j,a,b) for j in range(-m,m+1) for a in range(j%2,2*n+1,2) if a or p==1 for b in range(j%2,2*n+1,2) if b or q==1]
 r=f['r'].astype(object);im=f['i'].astype(object);assert r.shape[1]==len(lab)
 w=np.array([(1 if a==0 else 2)*(1 if b==0 else 2)*(D*j*j)**2 for j,a,b in lab],object)
 S=int(np.sum((r[0]*r[0]+im[0]*im[0])*w)*2+np.sum((r[1:]*r[1:]+im[1:]*im[1:])*w))
 M=F(T,4)*pi_hi*sqrtup(F(S,Vden**2))
 mom.append(dict(parity=[p,q],integrated_common_charge_GHz_ns_bound=float(M),exact=str(M)))
# Approximate R09 candidate norm bound from verified initial + integrated residual (<2.21e-7).
# In a parallel layer, V maps computational basis to products of parity-separated candidates.
# For arbitrary computational input, operator norm follows from orthogonality of the sectors.
# R10 Loewner common C perturbation only, differential charging/local pulse identical.
nu=F('1.00000023');moment=max(F(z['exact']) for z in mom);K=6*2*pi_hi*24*nu**23*moment
# Pointwise maximum over sectors: max f_i(t)<=sum f_i(t) gives rigorous integrated bound.
# For arbitrary computational superposition across parities, replace 24*max integral with 24*sum integrals.
K=6*2*pi_hi*24*nu**23*sum(F(z['exact']) for z in mom)
# Existing endpoint/residual per-edge bound; tensor residual sum is multiplied by nu**23.
base_gate=F('0.0000003946')*144*nu**23
# Use strict positive gap from desired 1% (separately allocate common-C coherent mismatch 0.001).
tol=F('.001');delta=tol/(K+tol)
# Unswitched Josephson bridge W bounded by 4, in frequency units; 120 idle edges per layer.
idle_edges=120;idle_factor=6*2*pi_hi*T*idle_edges*4
idle_hz=tol/idle_factor*10**9
# Local absolute control-drive bounds and measurement envelope, separate gate-only hazard.
N=48;tg=F('480e-9');tr=F('799.155e-9');rate=F(100);Tphi=F('.020');eta_rows=json.load(open(P/'r09_decoder.json'))['rows'];pnom=4*sum(max(json.load(open(f))['tail_end_branch_error']) for f in glob.glob(str(P/'r09_qnd_t*_L12_J3_dt0.5_K5.json')))
assert len(glob.glob(str(P/'r09_qnd_t*_L12_J3_dt0.5_K5.json')))==12
budget=[]
for row in eta_rows:
 pg=F(row['assignment_upper_exact_fraction']);gate_part=base_gate+N*rate*tg+N*tg/(2*Tphi)
 # Full instrument QND includes all readout-phase quantum branch loss, so DO NOT double-count gate hazard there.
 rem=F('.01')-pg-gate_part
 # Allocate 1/4 margin to receiver TV + 1/4 to hardware/coherence mismatch, half to QND.
 qnd=rem/2;tv=rem/4;coh=rem/4
 # Joint leakage inequality p <= (A+sqrt(B))². Equal amplitude allocation is a sufficient rectangle.
 A=sqrtup(qnd)/2; # use DOWN rounding for acceptance threshold
 A=F(int(A*10**12)-1,10**12);B=A*A
 budget.append(dict(eta=row['eta'],gate_only_error=float(gate_part),decoder_error=float(pg),remaining_total_readout_and_hardware_error=float(rem),joint_qnd_allowance=float(qnd),receiver_TV_allowance=float(tv),hardware_mismatch_allowance=float(coh),per_bit_qnd_if_uniform_union=float(qnd/N),max_integrated_coherent_cross_A=float(A),max_integrated_jump_B=float(B),illustrative_full_round_local_R09=float(gate_part+pg)+pnom,local_diagnostic_only=True))
# Physical transformer condition: perfect mutual coupling but finite magnetizing inductance, no leakage.
# At lower edge f=4.9GHz, X=2pi*Ls*(f0^2/f-f); Lp >= (1+1/eps)*Ls*((f0/f)^2-1).
# This is a necessary condition for uncompensated lossless series branch, not a system-level tolerance.
rows=list(csv.DictReader(open(P/'robust_filter.csv')));fstop=F('4.9');Lser=F(50)*F('1.4')/(2*pi_lo*F('80e6')) # upward conservative numerical value
transform=[]
for row in rows:
 f0=F(row['fr_GHz']);Lmin=101*Lser*((f0/fstop)**2-1);Lf=F(1)/( (2*pi_lo*f0*10**9)**2 * (F('1.4')/(50*2*pi_hi*F('80e6'))) )
 # shunt compensation, input ideal k=1 finite Lp=2Lf, referred inductive load 2Lf, n=1/8 -> secondary 128Lf.
 transform.append(dict(tone=int(row['tone']),fr_GHz=float(f0),series_magnetizing_L_uH_required_1pct_at_4p9=float(Lmin*10**6),shunt_primary_L_nH_example=float(2*Lf*10**9),shunt_secondary_L_nH_example=float(128*Lf*10**9),shunt_secondary_load_L_nH_example=float(128*Lf*10**9)))
# Conditional convex wall energy ledger; added electrical heat has exergy price, existing overhead not double-counted.
sys=json.load(open(P/'r09_system.json'));fac=sys['facility'];thermal=[]
for z in fac:
 if z['extra_4K_W']<0:continue
 W=z['wall_W'];Q=z['extra_20mK_W'];M=z['extra_4K_W'];time=sys['round_s']
 thermal.append(dict(cryo=z['cryo'],base_W=W,cold_margin_W=Q,extra_4K_W=M,per_extra_cap_cold_nW_if_equal=Q/1436*1e9,per_star_cold_nW_if_equal=Q/127*1e9,per_transformer_cold_nW_if_equal=Q/96*1e9,per_edge_cold_fJ_if_equal=Q*time/144*1e15,base_energy_per_success_mJ_at_99pct=W*time/.99*1000,exergy_full_margin_W=Q*14999+M*(300/4.2-1)))
res=dict(common_moment=mom,charging_mismatch_round_multiplier=float(K),charging_mismatch_round_multiplier_exact=str(K),delta_sufficient_for_0p001=float(delta),idle_EJ_Hz_sufficient_for_0p001=float(idle_hz),ideal_gate_bound_with_tensor_norm=float(base_gate),protocol=budget,transformer=transform,thermal=thermal,scope='Exact rational sufficient bounds for defined common-C perturbation and ideal polynomial candidate; instrument acceptances and physical transformer design calculations, not measured component membership. Local QND results not certificates.')
# Explicit exact equal split of the first efficiency hardware allowance.
pg=F(eta_rows[0]['assignment_upper_exact_fraction']);hw=(F('.01')-pg-base_gate-N*rate*tg-N*tg/(2*Tphi))/8
res['joint_hardware_equal_split']=dict(error_each=float(hw),common_relative_delta_sufficient=float(hw/(K+hw)),idle_branch_Hz_sufficient=float(hw/idle_factor*10**9),common_relative_delta_exact=str(hw/(K+hw)))
L=50*1.4/(2*math.pi*80e6);res['direct_series_inductor']=dict(L_nH=L*1e9,self_resonance_cap_fF_at_7p2GHz=1/((2*math.pi*7.2e9)**2*L)*1e15,one_percent_reactance_parasitic_cap_fF=.01/1.01/((2*math.pi*7.2e9)**2*L)*1e15)
(P/'r10_bounds.json').write_text(json.dumps(res,indent=2));print(json.dumps({k:v for k,v in res.items() if k!='charging_mismatch_round_multiplier_exact'},indent=2))
