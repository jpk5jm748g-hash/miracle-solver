#!/usr/bin/env python3
"""Analytic inverse-engineered three-mode local harmonic transport; numbers are model inputs/diagnostics."""
import json,numpy as np
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data';j=json.loads((D/'v4_h3_geometry.json').read_text());h=j['refinement'][-1];mass=1836.15267343;g=np.array([3,1.5,1.5])/mass;k=np.array([h['diagonal_Eh_per_bohr2']+2*h['offdiagonal_Eh_per_bohr2'],h['diagonal_Eh_per_bohr2']-h['offdiagonal_Eh_per_bohr2'],h['diagonal_Eh_per_bohr2']-h['offdiagonal_Eh_per_bohr2']]);w=np.sqrt(g*k);d=np.array([.10,.05,-.05]);s=np.linspace(0,1,10001);z=10*s**3-15*s**4+6*s**5;z2=60*s-180*s*s+120*s**3;rows=[]
for Tfs in [50,100,200]:
 T=Tfs/.024188843265857;q=d[:,None]*(1-z);qc=q-d[:,None]*z2/(T*T*w[:,None]**2);# equal componentwise force error bound (Eh/bohr) to ensure 1-epsilon overlap
 tol=np.sqrt(-np.log1p(-1e-6)/(T*T*np.sum(g/(2*w))));rows.append(dict(T_fs=Tfs,initial_mode_displacement_bohr=d.tolist(),peak_center_correction_bohr=np.max(abs(qc-q),axis=1).tolist(),peak_center_displacement_bohr=np.max(abs(qc),axis=1).tolist(),max_componentwise_force_error_Eh_per_bohr=float(tol),ideal_harmonic_fidelity='exactly 1 by forced oscillator solution'))
out=dict(mode_order='symmetric, degenerate E, degenerate E',g_au=g.tolist(),k_au=k.tolist(),omega_au=w.tolist(),protocols=rows);(D/'v4_shape_control.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
