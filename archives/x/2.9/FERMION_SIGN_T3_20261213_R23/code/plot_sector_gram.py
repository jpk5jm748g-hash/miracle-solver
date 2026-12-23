#!/usr/bin/env python3
"""Reproducible visualization of independent Fock and HS calculations."""
from pathlib import Path
import json
import matplotlib.pyplot as plt
import numpy as np
here=Path(__file__).resolve().parents[1]
d=json.loads((here/'results/gram_verification.json').read_text())
a=np.array(d['spin_charge_unsliced'])
b=np.array(d['spin_charge_trotter_HS'])
fig,ax=plt.subplots(figsize=(6.6,3.5))
ax.plot(a[:,0],a[:,3],marker='o',linewidth=1.5,label='Exact Fock Hamiltonian')
ax.plot(b[:,0],b[:,3],marker='x',linestyle='--',linewidth=1.2,label='M=2 Gaussian/Ising HS')
ax.set_xlabel('Charge / spin field magnitude (energy units)')
ax.set_ylabel(r'$Z_{\rm spin}(h)-Z_{\rm charge}(\mu)$,  $h=\mu$')
ax.set_title(r'Positive spin-charge partition gap, 4-site twisted ring')
ax.axhline(0,linewidth=.6,color='gray')
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(here/'figures/spin_charge_gap_20261120.pdf')
fig.savefig(here/'figures/spin_charge_gap_20261120.png',dpi=180)
plt.close(fig)
