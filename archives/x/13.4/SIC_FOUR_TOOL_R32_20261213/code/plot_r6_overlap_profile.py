#!/usr/bin/env python3
"""Visualization ONLY; verification is in verify_r6_d6_interval.py."""
import json
from fractions import Fraction
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
json_path=root/'certificates/r6_d6_rational_interval_exact.json'
d=json.loads(json_path.read_text())
entries=d['overlap_error_coefficients']
ys=[float(Fraction(x['certified_abs_upper'])) for x in entries]
xs=list(range(1,len(ys)+1))
labels=[f"{a},{b}" for e in entries for a,b in [e['label']]]
fig,ax=plt.subplots(figsize=(9,4.5))
ax.semilogy(xs,ys,marker='o',linestyle='none',markersize=3.5,label='Certified rational upper bound')
ax.axhline(1e-95,linestyle='--',label='Strict threshold 10$^{-95}$')
ax.set_xlabel('Nonidentity Weyl displacement (lexicographic index)')
ax.set_ylabel('Absolute squared-overlap error (upper bound)')
ax.set_title('Dimension six: 35 certified nonidentity overlaps')
ax.set_xlim(0,36)
ax.legend(frameon=False,loc='upper right')
ax.grid(True,axis='y',alpha=0.2)
fig.tight_layout()
(root/'figures').mkdir(exist_ok=True)
fig.savefig(root/'figures/R6_d6_error_profile.png',dpi=160)
plt.close(fig)
