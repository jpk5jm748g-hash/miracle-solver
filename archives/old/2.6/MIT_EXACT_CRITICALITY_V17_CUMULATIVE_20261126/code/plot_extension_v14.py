#!/usr/bin/env python3
"""Render numerical-versus-analytic controlled-S path checks (no fitted curves)."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent.parent
rows=json.loads((root/'data/v14_exact_nonclifford_checks.json').read_text())['weighted_path_certificate']
xs=np.array([x['edges'] for x in rows]); fine=np.linspace(1,6,400)
def a(ell): return (np.sqrt(2)-1)**ell
fig,ax=plt.subplots(figsize=(6.5,3.5))
ax.plot(fine,2*a(fine)/(1+a(fine)**2),label='Proved lower bound')
ax.plot(xs,[r['min_concurrence'] for r in rows],'o',label='Exact finite-state minimum')
ax.set_xlabel('Shortest-path length (edges)'); ax.set_ylabel('Concurrence')
ax.set_ylim(bottom=0); ax.set_xlim(0.8,6.2); ax.legend(loc='upper right'); ax.grid(alpha=.18)
fig.tight_layout();fig.savefig(root/'figures/v14_weighted_concurrence.pdf');fig.savefig(root/'figures/v14_weighted_concurrence.png',dpi=150);plt.close(fig)
fig,ax=plt.subplots(figsize=(6.5,3.5))
ax.plot(fine,2*a(fine)**2/(1+a(fine)**2),label='Proved lower bound')
ax.plot(xs,[r['min_filter_success'] for r in rows],'s',label='Exact finite-state minimum')
ax.set_xlabel('Shortest-path length (edges)');ax.set_ylabel('Heralded Bell-filter probability')
ax.set_ylim(bottom=0);ax.set_xlim(0.8,6.2);ax.legend(loc='upper right');ax.grid(alpha=.18)
fig.tight_layout();fig.savefig(root/'figures/v14_weighted_filter.pdf');fig.savefig(root/'figures/v14_weighted_filter.png',dpi=150);plt.close(fig)
print('V14 figures: two independent PDF figures and PNG previews')
