import json
from pathlib import Path
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
p=json.loads((root/'data/point_deepnote.json').read_text()); f=json.loads((root/'data/finite_deepnote.json').read_text())
r=[4.6,4.8,5.0]; ff=sorted(f[1:],key=lambda x:x['R'])
fig,ax=plt.subplots(figsize=(6.0,3.4));ax.plot(r,[abs(v)*1e9 for v in p['weak_imag_Eh']], 'o-',label='Point-Coulomb orbitals');ax.plot(r,[abs(v['weak_imag_Eh'])*1e9 for v in ff], 's--',label='Finite Gaussian charge orbitals');ax.set(xlabel='Assumed common RMS nuclear radius (fm)',ylabel=r'$|\mathrm{Im}\,H_{ps}|$ ($10^{-9}\,E_h$)');ax.grid(alpha=.25);ax.legend(frameon=False);fig.tight_layout();fig.savefig(root/'data/weak_radius.pdf');plt.close(fig)
