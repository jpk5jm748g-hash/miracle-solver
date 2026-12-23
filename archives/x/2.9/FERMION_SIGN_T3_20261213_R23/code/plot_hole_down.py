#!/usr/bin/env python3
"""Render the local-Hubbard full-three-axis transfer-matrix convergence figure."""
from pathlib import Path
import json, matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
a=json.loads((root/'results/hole_down_3d_verification.json').read_text())
fig,ax=plt.subplots(figsize=(7.2,4.3))
for key,name in [('3','3-site ring'),('3x3','3 x 3 torus')]:
    tests=a[key]['Trotter_tests']; xx=[int(v) for v in tests]; yy=[tests[str(v)]['relative_trotter_error'] for v in xx]
    ax.loglog(xx,yy,marker='o',label=name)
ax.set_xticks([1,2,4,8],labels=['1','2','4','8'])
ax.set_xlabel('Number of imaginary-time slices M')
ax.set_ylabel('Relative partition-function error')
ax.grid(True,which='both',alpha=.3)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(root/'figures/hole_down_trotter.pdf');plt.close(fig)
print('Saved figures/hole_down_trotter.pdf')
