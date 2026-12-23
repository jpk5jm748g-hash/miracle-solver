#!/usr/bin/env python3
"""Reproduce R15 exact small-volume figures. All plotted data computed from the
same finite number-conserving Hamiltonian as r15_exact_ed.py."""
from pathlib import Path
import json
import numpy as np
import scipy.linalg as la
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from r15_exact_ed import matrices,thermal
ROOT=Path(__file__).resolve().parent.parent
RES=ROOT/'results'; FIG=ROOT/'figures'
FIG.mkdir(exist_ok=True)
flux=np.linspace(0.,.5,13);d=3;g=.055
F=[];Fshift=[]
for ph in flux:
    for x,out in [(ph,F),(ph+.5,Fshift)]:
        H=matrices(float(x),d,g)[0]
        out.append(thermal(la.eigvalsh(H,check_finite=False))[1])
F=np.asarray(F);Fshift=np.asarray(Fshift)
record={'flux_phi':flux.tolist(),'free_energy_eV':F.tolist(),
        'half_shifted_free_energy_eV':Fshift.tolist(),
        'maximum_half_period_energy_difference_eV':float(np.max(abs(F-Fshift)))}
(RES/'r15_flux_periodicity.json').write_text(json.dumps(record,indent=2))
fig,ax=plt.subplots(figsize=(6.5,3.4))
ax.plot(flux,F-F[0],'-o',ms=3.5,label=r'$F(\phi)-F(0)$')
ax.plot(flux,Fshift-F[0],':x',ms=5,label=r'$F(\phi+1/2)-F(0)$')
ax.set(xlabel=r'Electron flux $\phi=\Phi/(h/e)$',ylabel=r'Canonical free-energy shift (eV)')
ax.set_title('Exact half-electron-flux periodicity without anomalous condensate')
ax.legend(fontsize=8);fig.tight_layout()
fig.savefig(FIG/'r15_exact_half_flux.pdf');fig.savefig(FIG/'r15_exact_half_flux.png',dpi=150)
plt.close(fig)
rows=json.loads((RES/'r15_exact_ed.json').read_text())
for item in ['r15_phonon_cutoff_5.json','r15_phonon_cutoff_6.json']:
    rows.append(json.loads((RES/item).read_text()))
sel=sorted([r for r in rows if r['coupling_g_eV']>0],key=lambda r:r['phonon_truncation'])
bare=[r for r in rows if r['coupling_g_eV']==0][0]
fig,ax=plt.subplots(figsize=(6.5,3.5))
x=[r['phonon_truncation'] for r in sel]
ax.plot(x,[r['phonon_Q_susceptibility_bosonic_0_nu_2nu_eV_inv'][0] for r in sel],'-o',label=r'$\chi_{QQ}(0)$, $g=55$ meV')
ax.plot(x,[r['phonon_Q_susceptibility_bosonic_0_nu_2nu_eV_inv'][1] for r in sel],'-s',label=r'$\chi_{QQ}(i\nu_1)$, $g=55$ meV')
ax.axhline(bare['phonon_Q_susceptibility_bosonic_0_nu_2nu_eV_inv'][0],ls='--',lw=1,label=r'$\chi_{QQ}(0)$, $g=0$, $n_{ph}=3$')
ax.set(xlabel='Retained oscillator Fock states',ylabel=r'Thermal phonon susceptibility (eV$^{-1}$)')
ax.legend(fontsize=8);fig.tight_layout()
fig.savefig(FIG/'r15_full_phonon_feedback.pdf');fig.savefig(FIG/'r15_full_phonon_feedback.png',dpi=150)
plt.close(fig)
print('max half-flux discrepancy:',record['maximum_half_period_energy_difference_eV'])
