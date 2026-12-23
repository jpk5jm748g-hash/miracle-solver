#!/usr/bin/env python3
"""Vector scientific figure solely from independently saved numeric results."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p=Path(__file__).resolve().parent.parent
r=json.loads((p/'results'/'all_slice_canonical.json').read_text())
fig,axes=plt.subplots(1,2,figsize=(11.2,4.0))
ax=axes[0]
for key,label,marker in [('interacting_3site_one_pair','3-site, one pair','o'),
                         ('mobius_parity_k2_ring','5-site Möbius, k=2','s')]:
    vals=sorted([c for c in r['experimental_cases'] if c['name']==key],key=lambda x:x['M'])
    ax.semilogy([x['M'] for x in vals], [abs(x['relative_trotter_error']) for x in vals], marker=marker, label=label, linewidth=1.4)
ax.set_xlabel('Imaginary-time slices M')
ax.set_ylabel('Absolute relative Trotter error')
ax.set_title('(a) Full-quantum convergence')
ax.grid(alpha=.22)
ax.legend(frameon=False,fontsize=8)

ax=axes[1]
a=r['all_M_curvature']; mm=[v['M'] for v in a]
ax.plot(mm,[v['smallest_eigenvalue'] for v in a],'-o',label='Minimum Hessian eigenvalue')
ax.plot(mm,[v['proved_lower_bound'] for v in a],'--',label='Rigorous lower bound')
ax.plot(mm,[v['largest_eigenvalue'] for v in a],':',label='Upper bound = 1')
ax.set_title('(b) All-M Gaussian HS curvature')
ax.set_xlabel('Imaginary-time slices M')
ax.set_ylabel('Hessian eigenvalue')
ax.set_ylim(0,1.09)
ax.grid(alpha=.22)
ax.legend(frameon=False,fontsize=8)
fig.tight_layout()
fig.savefig(p/'figures'/'all_slice_canonical_verification.pdf',bbox_inches='tight')
fig.savefig(p/'figures'/'all_slice_canonical_verification.png',dpi=160,bbox_inches='tight')
plt.close(fig)
