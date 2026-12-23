import json, numpy as np
from pathlib import Path
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
v=json.loads((P/'ac_n20_crossvalidation.json').read_text())['results']
r=json.loads((P/'ac_angular_residual.json').read_text())['results']
xx=[x['N'] for x in v]; yy=[x['code_error'] for x in v]
fig,ax=plt.subplots(figsize=(7.7,3.65))
ax.plot(xx,yy,'o-',label='Code isometry error on N angular modes')
ax.axhline(.01/24,ls='--',label='Gate criterion 0.01 / 24')
ax.set_yscale('log');ax.set_xlabel('Paired angular Fourier modes (N)');ax.set_ylabel('Operator-norm error');ax.grid(alpha=.25);ax.legend(fontsize=8,loc='upper right')
ax.set_title('Physical Coulomb mean + conditional contrast + one AC jet drive',fontsize=10)
fig.tight_layout();fig.savefig(P/'figure_28_gate_cutoff.pdf');fig.savefig(P/'figure_28_gate_cutoff.png',dpi=170);plt.close(fig)
fig,ax=plt.subplots(figsize=(7.7,3.65))
ax.plot([x['N'] for x in r],[x['bound_segment_cauchy_schwarz'] for x in r],'o-',label='Duhamel time-integrated residual upper bound')
ax.axhline(7.3158884574020377e-7,ls=':',label='Analytic Coulomb m >= 12 tail for T_dim=180')
ax.set_yscale('log');ax.set_xlabel('Angular Galerkin mode count');ax.set_ylabel('Amplitude error upper bound');ax.grid(alpha=.25);ax.legend(fontsize=8)
ax.set_title('Posterior angular truncation assessment',fontsize=10)
fig.tight_layout();fig.savefig(P/'figure_29_angular_residual.pdf');fig.savefig(P/'figure_29_angular_residual.png',dpi=170);plt.close(fig)
print('figures',P/'figure_28_gate_cutoff.pdf',P/'figure_29_angular_residual.pdf')
