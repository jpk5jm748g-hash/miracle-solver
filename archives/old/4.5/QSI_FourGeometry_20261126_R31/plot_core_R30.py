"""Regenerate the finite normal-form residual plot from the certificate."""
import json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
x=json.load(open('data/core_R30_certificate.json'))
fig,ax=plt.subplots(figsize=(6.4,3.6))
for r in x['cycle_normal_forms']:
    ax.plot([a['lambda'] for a in r['samples']],[a['residual_over_lambda4'] for a in r['samples']],marker='o',label=f"{r['n']} spins, phase {r['phase']}")
ax.set_xlabel('Dimensionless exchange $\\lambda$'); ax.set_ylabel('Residual norm / $\\lambda^4$');ax.set_title('Finite-cycle normal-form regression');ax.legend(fontsize=8);fig.tight_layout();fig.savefig('figures/core_R30_normal_form.png',dpi=200)
