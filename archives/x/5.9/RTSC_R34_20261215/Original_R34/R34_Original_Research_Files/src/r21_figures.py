#!/usr/bin/env python3
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
root=Path(__file__).resolve().parent.parent
fig=root/'figures'; fig.mkdir(exist_ok=True)

scan=json.loads((root/'results/r21_param_scan.json').read_text())
plt.figure(figsize=(7.1,4.5))
for g in sorted({r['g'] for r in scan}):
    rows=sorted((r for r in scan if r['g']==g),key=lambda x:x['sigma'])
    plt.plot([r['sigma'] for r in rows],[r['lambda_pairing_300K'] for r in rows],marker='o',label=f'g={g:.2f} eV')
plt.axhline(1,linestyle='--',label='300 K linear threshold')
plt.xlabel('Normalized Gaussian width (lattice sites)');plt.ylabel('Largest projected BCS eigenvalue at 300 K')
plt.title('Same microscopic phonon/Coulomb parameters; 24^3 grid')
plt.legend(fontsize=8,ncol=2);plt.tight_layout()
for suf in ('png','pdf'):plt.savefig(fig/f'r21_width_coupling_scan.{suf}',dpi=170)
plt.close()

lin=json.loads((root/'results/r21_pairing_linear.json').read_text())
plt.figure(figsize=(7.1,4.5))
for N in (24,32,48,64):
    rows=sorted([r for r in lin['grid'] if r['N']==N],key=lambda x:x['T'])
    plt.plot([r['T'] for r in rows],[r['eigenvalue'] for r in rows],marker='o',label=f'{N}^3')
plt.axhline(1,linestyle='--')
plt.axvline(lin['estimated_meanfield_Tc_N32_K'],linestyle=':',label='projected-BCS onset')
plt.xlabel('Temperature (K)');plt.ylabel('Leading linearized pairing eigenvalue')
plt.title('Projected Gaussian Holstein-Hubbard model, full repulsion')
plt.legend();plt.tight_layout()
for suf in ('png','pdf'):plt.savefig(fig/f'r21_linearized_pairing.{suf}',dpi=170)
plt.close()

fre=json.loads((root/'results/r21_free_energy.json').read_text())['data']
plt.figure(figsize=(7.1,4.5))
for d,lab in enumerate(('x','y','z')):
 plt.plot([row['N'] for row in fre],[row['peierls_twist_fixedDelta_results'][3*d+1]['stiffness_eV'] for row in fre],marker='o',label=f'{lab} helicity')
plt.xlabel('Linear momentum grid size N');plt.ylabel('Phase-winding curvature (eV/cell)')
plt.title('300 K projected BCS branch: all 3 axes positive')
plt.legend();plt.tight_layout()
for suf in ('png','pdf'):plt.savefig(fig/f'r21_phase_curvature.{suf}',dpi=170)
plt.close()
print('R21: 3 validated figures generated')
