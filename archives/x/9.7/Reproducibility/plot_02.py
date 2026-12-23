#!/usr/bin/env python3
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
P=Path(__file__).resolve().parent
fg=json.loads((P/'finite_gap.json').read_text())['rows']
base=json.loads((P/'electrode_fd.json').read_text())['grid_results']
ref=json.loads((P/'reflection_certificate.json').read_text())['finite_galerkin_tests']
J=json.loads((P/'jet_control.json').read_text())
se=json.loads((P/'sensor_smooth.json').read_text())['results']
orig=json.loads((P/'sensor_thermal.json').read_text())['finite_annulus_weighting_mode']
# figure 1
fig,ax=plt.subplots(figsize=(6.5,3.8))
xx=np.arange(4)
ax.plot(xx,[x['calibration']['mesh_averaged_electric_energy_J']*1e17 for x in fg],marker='o',label='Finite smooth grounded gap')
ax.plot(xx,[x['calibration']['mesh_averaged_electric_energy_J']*1e17 for x in base],marker='s',label='Sharp patch edges')
ax.set_xticks(xx,[str(x['grid'][0])+'x'+str(x['grid'][1])+'x'+str(x['grid'][2]) for x in fg],rotation=15)
ax.set_ylabel('Numerical cycle-avg field energy (1e-17 J)')
ax.set_xlabel('3-D finite-difference mesh')
ax.legend(fontsize=9);ax.set_title('Finite-gap electrostatic benchmark (not converged)')
fig.tight_layout();fig.savefig(P/'figure_24_gap_energy.pdf');fig.savefig(P/'figure_24_gap_energy.png',dpi=160);plt.close(fig)
# figure 2
fig,ax=plt.subplots(figsize=(6.3,3.7))
rr=[x for x in ref if x['waveform']=='bounded_16pi']
ax.plot([len(x['modes']) for x in rr],[x['full_code_operator_norm_error'] for x in rr],marker='o',label='Optimized in 3 levels, tested in full space')
ax.axhline(np.sin(np.pi/8),linestyle='--',label='Exact reflection bound = sin(pi/8)')
ax.set_xticks([12,16,20]);ax.set_xlabel('J-invariant angular Galerkin dimension');ax.set_ylabel('Full-code isometry operator error')
ax.set_ylim(0,1);ax.legend(fontsize=9,loc='lower right');ax.set_title('Symmetry obstruction independent of pulse shaping')
fig.tight_layout();fig.savefig(P/'figure_25_reflection.pdf');fig.savefig(P/'figure_25_reflection.png',dpi=160);plt.close(fig)
# figure 3
fig,ax=plt.subplots(figsize=(6.3,3.7))
th=np.linspace(0,2*np.pi,600)
r=20
hfun=-(r**-2)*np.sin(2*th)+(r**-4)*np.sin(4*th)-(r**-6)*np.sin(6*th)/3
ax.plot(th,hfun*1e3)
ax.set_xlabel('Toroidal angle θ (rad)');ax.set_ylabel('Jet-preserving h × 1000 (dimensionless)');ax.set_title('Nonzero even-parity field with zero trap jets')
fig.tight_layout();fig.savefig(P/'figure_26_jet_field.pdf');fig.savefig(P/'figure_26_jet_field.png',dpi=160);plt.close(fig)
# figure 4
fig,ax=plt.subplots(figsize=(6.3,3.7))
ax.plot(range(4),[x['charge_contrast_e'] for x in orig],marker='s',label='Step-boundary pickup')
ax.plot(range(4),[x['contrast_in_e'] for x in se],marker='o',label='Smoothed pickup')
ax.set_xticks(range(4),[str(x['grid'][0])+'x'+str(x['grid'][1])+'x'+str(x['grid'][2]) for x in se],rotation=15)
ax.set_ylabel('Electrostatic induced-charge contrast / e');ax.set_title('Same annular geometry, boundary-profile dependence')
ax.legend(fontsize=9);fig.tight_layout();fig.savefig(P/'figure_27_sensor.pdf');fig.savefig(P/'figure_27_sensor.png',dpi=160);plt.close(fig)
print('FIGURES R49 4 pdf 4 png')
