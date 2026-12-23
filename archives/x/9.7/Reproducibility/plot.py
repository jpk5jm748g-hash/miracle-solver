"""R48 reproducible plots, using computed JSON only; no measured points."""
from pathlib import Path
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
G=json.loads((P/'electrode_fd.json').read_text())['grid_results']
Q=json.loads((P/'quantum_projected.json').read_text())
S=json.loads((P/'sensor_thermal.json').read_text())
width=np.array([r['grid'][0] for r in G])
fig,ax=plt.subplots(figsize=(7,3.5),layout='constrained')
for j in range(3):ax.plot(width,[d['calibration']['Floquet_secular_fraction'][j]*1000 for d in G],marker='o',label=f'Floquet mode {j+1}')
ax.set(xlabel='Radial nodes (joint 3D mesh refinement)',ylabel='Computed local secular frequency (MHz)',title='Finite patch electrode, calibrated trap: mesh dependence')
ax.legend(frameon=False,ncol=3,fontsize=8);ax.grid(alpha=.2)
fig.savefig(P/'figure_20_floquet_mesh.pdf');fig.savefig(P/'figure_20_floquet_mesh.png',dpi=160);plt.close(fig)

fig,ax=plt.subplots(figsize=(7,3.3),layout='constrained')
for j,label in enumerate(['target n=+1','wrong n=-1','other outside {0,1}']):
    vals=[r['P_at_T_target'] if j==0 else r['P_at_T_wrong'] if j==1 else r['P_at_T_outside_0_1'] for r in Q['angular_mode_convergence']]
    ax.plot([r['n_cut']*2+1 for r in Q['angular_mode_convergence']],100*np.array(vals),marker='o',label=label)
ax.set(xlabel='Number of angular modes',ylabel='Probability (%)',title='Static Coulomb: projected electron dynamics at 43.419 us',ylim=(0,104))
ax.legend(frameon=False,fontsize=9);ax.grid(alpha=.2)
fig.savefig(P/'figure_22_modal_transitions.pdf');fig.savefig(P/'figure_22_modal_transitions.png',dpi=160);plt.close(fig)

fig,ax=plt.subplots(figsize=(7,3.5),layout='constrained')
ax.plot(width,[r['calibration']['mesh_averaged_electric_energy_J'] for r in G],marker='s')
ax.set(xlabel='Radial nodes (simultaneous angular/vertical refinement)',ylabel='Cycle-averaged electric field energy (J)',title='Sharp, zero-gap electrode patches: mesh-dependent energy')
ax.ticklabel_format(style='sci',axis='y',scilimits=(0,0));ax.grid(alpha=.2)
fig.savefig(P/'figure_21_patch_energy.pdf');fig.savefig(P/'figure_21_patch_energy.png',dpi=160);plt.close(fig)

fig,ax=plt.subplots(figsize=(7,3.5),layout='constrained')
x=np.geomspace(2e-4,300,150)
f=np.asarray(S['passive_thermal_RF_proton_secular_Hz'])
from scipy.constants import h,k
p=np.array([np.prod(-np.expm1(-h*f/(k*T))) for T in x])
ax.semilogx(x,p,label='3-mode single proton ground probability')
ax.axvline(S['max_passive_Gibbs_temperature_K_for_6x_pure_3D_ground_prep_at_entire_R45_residual'],linestyle='--',label='six-preparation conditional threshold')
ax.set(xlabel='Passive equilibration temperature (K)',ylabel='Ground-state probability',title='Temperature condition if every ancilla must be a motional ground state',ylim=(-.05,1.05))
ax.grid(alpha=.2);ax.legend(frameon=False,fontsize=8)
fig.savefig(P/'figure_23_passive_prep.pdf');fig.savefig(P/'figure_23_passive_prep.png',dpi=160);plt.close(fig)
print('R48_PLOTS_SUCCESS')
