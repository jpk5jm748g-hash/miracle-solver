#!/usr/bin/env python3
"""Exact false-herald margin and fixed-horizon resource ledger; no new hardware data."""
from fractions import Fraction as F
from pathlib import Path
import json
P=Path(__file__).resolve().parent
x=F(2,5);z=F(3,50);h=F(99,100);q=(h*x)**2*(z-z**3/6)**4/2;d=F(1,10**9)
# For geometric independent pair counts p2*p0=p1^2, same-arm conditional accept a,
# opposite-arm conditional accept b, identical photon transmission. False/true >= 2a/b.
ratio=(1-q)*d/(2*q);assert ratio<F(1,2000)
# Verify identity for many rational squeezing parameters (analytic identity proved separately).
for i in range(1,1000):
    lam=F(i,1000);p0=1-lam;p1=p0*lam;p2=p0*lam**2;assert p0*p2==p1*p1
r=json.loads((P/'design_r09.json').read_text())['best_grid'];J=r['n']*r['blocks'];sec=23*86400;slots=sec*5*10**9//3;eligible=slots-1666*J;mu=eligible*q;exp=(mu-J)**2/(2*mu);assert mu>J and exp>56
# Upper bound due solely to a fixed horizon (even if acquisition or hashing completes earlier).
rate=F(r['net'],sec)
frame=69+r['blocks']*((r['output_bits']+7)//8);raw=r['blocks']*((r['raw_bits']+7)//8)
# minimum target-size allocations, excludes filesystem overhead, hash temporaries, OS buffers.
report=dict(q_lower=str(q),same_arm_to_opposite_accept_ratio_upper=str(ratio),ratio_decimal=float(ratio),beta_half_alpha_upper=float(ratio/2),geometric_identity_tests=999,acquisition_horizon_days=23,honest_timeout_chernoff=float(exp),accepted_net_per_horizon_bit_s=float(rate),resource_bytes=dict(private_original_records=19*J,private_symbols=J,packed_raw=raw,common_seed=(r['common_seed_bits']+7)//8,all_setting_seeds=r['blocks']*((r['settings_seed_bits']+7)//8),one_frame=frame,three_lane_frames=3*frame,pass_abort_envelopes=2*frame),scope='Geometric pair-count alternative and inherited independent switched-source honest model; no hardware measurement or equivalence of models.')
(P/'verification_physics_r09.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
