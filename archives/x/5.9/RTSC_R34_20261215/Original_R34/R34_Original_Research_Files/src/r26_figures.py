#!/usr/bin/env python3
"""R26 manuscript figure: observed low-boson-cutoff transverse secants.
These numerical secants are NOT certified full-Fock nor thermodynamic Meissner values.
"""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
rows=[json.loads((ROOT/f'results/r26_transverse_M{m}.json').read_text()) for m in (1,2)]
plt.figure(figsize=(6.0,3.7))
vals=[x['transverse_finite_flux_secant_eV'] for x in rows]
plt.plot([1,2],vals,'o-',label='Finite-$q$ transverse secant (300 K)')
plt.ylim(min(vals)-.06,max(vals)+.06)
plt.xlabel('Maximum total phonon number $M$ (calculated)')
plt.ylabel('$(F(a)+F(-a)-2F(0))/a^2$  [eV]')
plt.xticks([1,2]);plt.grid(alpha=.25)
plt.title('Same 3D two-channel electron-ion Gibbs matrix')
plt.tight_layout()
plt.savefig(ROOT/'figures/r26_transverse_finite_cluster.pdf')
plt.close()
print('R26_FIGURE_RENDERED')
