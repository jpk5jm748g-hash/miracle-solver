#!/usr/bin/env python3
"""One-command reproducible numerical experiments and figure generation."""
import os,json,time,hashlib,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.sparse.linalg import eigsh,spsolve
from lattice import Parameters,build,exact_edge_mode,analytical_radial_bulk,gaussian_certification
from interval_cert import certify
from fem_torus import solve
from bulk_t3 import verify as verify_bulk_t3

ROOT=Path(__file__).resolve().parents[1]
(ROOT/'results').mkdir(exist_ok=True)
(ROOT/'figures').mkdir(exist_ok=True)
p=Parameters()
K,V,info=build(p)
psi,lam,q=exact_edge_mode(p,p_angular=1,sigma=-1,twisted=True)
Kunt,_,_=build(p,twisted=False)
psiunt,lamunt,_=exact_edge_mode(p,p_angular=1,sigma=-1,twisted=False)
resid=np.linalg.norm(K@psi-lam*psi)
residunt=np.linalg.norm(Kunt@psiunt-lamunt*psiunt)
assert resid<1e-12 and residunt<1e-12
interval=certify()
gaus=gaussian_certification(p)
# computed eigenvalues near the predicted edge eigenvalue of full graph
valcalc=np.sort(eigsh(K,k=20,sigma=lam,which='LM',tol=1e-11,return_eigenvectors=False))
# passivity and positive pinning tested in constructor
eta=0.3  # imaginary frequency stiffness eta=omega*c [N/m]
# Use a real standing-wave combination of degenerate +/- momenta, allowing a real passive output damper.
phi=np.sqrt(2)*psi.real
assert abs(np.linalg.norm(phi)-1)<1e-12 and np.linalg.norm(K@phi-lam*phi)<1e-11
Gideal=np.vdot(phi, spsolve(K-(lam+1j*eta)*__import__('scipy').sparse.eye(p.dim),phi))
assert abs(Gideal-1/(-1j*eta)) < 1e-10
Kmanufact,Vman,infoman=build(p,sigma=0.0003,smooth_tau=0.7,seed=19)
Gman=np.vdot(phi,spsolve(Kmanufact-(lam+1j*eta)*__import__('scipy').sparse.eye(p.dim),phi))
psiplus,lamplus,_=exact_edge_mode(p,p_angular=1,sigma=+1,twisted=True)
phi_plus=np.sqrt(2)*psiplus.real
assert abs(np.linalg.norm(phi_plus)-1)<1e-12
Gcross=np.vdot(phi_plus,spsolve(Kmanufact-(lam+1j*eta)*__import__('scipy').sparse.eye(p.dim),phi))
Gcross_ideal=np.vdot(phi_plus,spsolve(K-(lam+1j*eta)*__import__('scipy').sparse.eye(p.dim),phi))
assert abs(Gcross_ideal)<1e-11

gapbound=p.global_gap_lower
gapG=gaus['global_gap_if_Gaussian_event_N_per_m']
assert gapG>0
# FEM calculations using explicitly 3D vector elasticity on two sectors.
fems=[]
for N,M,R in [(8,8,2),(12,10,2),(16,12,3),(24,16,4)]:
    f=solve(N=N,M=M,radial_rings=R,k=10)
    fems.append(f)
    print('FEM',N,M,R,'ndof',f['even']['ndof'],'odd/even squared min',f['lowest_odd_minus_even_omega_sq'],flush=True)

# Fig 1. schematic of torus/cross section
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(10,4.5))
ax=fig.add_subplot(121,projection='3d')
phi=np.linspace(0,2*np.pi,120);theta=np.linspace(0,2*np.pi,30)
PH,TH=np.meshgrid(phi,theta)
RR=3+.7*np.cos(TH)
ax.plot_surface(RR*np.cos(PH),RR*np.sin(PH),.7*np.sin(TH),alpha=.65,color='#3179a6',linewidth=0,rstride=1,cstride=3)
ax.set_title('Solid torus $S^1\\times D^2$ (geometry)')
ax.set_box_aspect((1,1,.28));ax.set_axis_off();ax.view_init(elev=28,azim=35)
ax2=fig.add_subplot(122)
r=np.arange(2*p.R+1)
weights=np.array([((-p.rho)**(ri//2) if ri%2==0 else 0) for ri in r]);weights/=np.linalg.norm(weights)
ax2.stem(r,np.abs(weights)**2,linefmt='C0-',markerfmt='C0o',basefmt='k-')
ax2.set_xlabel('Radial shell index $r$ (0 = outer boundary)')
ax2.set_ylabel('Boundary-mode intensity')
ax2.set_title('Exact SSH radial edge eigenvector')
fig.tight_layout();fig.savefig(ROOT/'figures'/'fig1_geometry_localization.pdf',bbox_inches='tight')
fig.savefig(ROOT/'figures'/'fig1_geometry_localization.png',dpi=180,bbox_inches='tight');plt.close(fig)

# Fig 2: holonomy spectra and global band enclosure
n=np.arange(p.N)
qplus=2*np.pi*n/p.N;qminus=(2*n+1)*np.pi/p.N
Eplus=p.K+4*p.kth*np.sin(np.pi/p.M)**2+4*p.klong*np.sin(qplus/2)**2
Emo=p.K+4*p.kth*np.sin(np.pi/p.M)**2+2*p.kp+4*p.klong*np.sin(qplus/2)**2
Emt=p.K+4*p.kth*np.sin(np.pi/p.M)**2+2*p.kp+4*p.klong*np.sin(qminus/2)**2
fig,axes=plt.subplots(1,2,figsize=(10.4,4.3))
axes[0].scatter(qplus,Eplus,label='even, periodic',s=21)
axes[0].scatter(qplus,Emo,label='odd, untwisted',marker='s',s=22)
axes[0].scatter(qminus,Emt,label='odd, twisted',marker='x',s=36)
axes[0].set_xlabel('$q$ [rad/cell]');axes[0].set_ylabel('Edge-band $m\\omega^2$ [N/m]')
axes[0].legend(fontsize=8);axes[0].set_title('Holonomy-shifted boundary dispersion')
g=p.radial_gap;B=p.bandwidth;v=p.center_norm
axes[1].axhspan(p.K-v,p.K+B+v,alpha=.23,label='edge packet enclosure')
axes[1].axhspan(p.K+B-g+v,p.K-v,alpha=.07,hatch='///',label='certified gap below')
axes[1].axhspan(p.K+B+v,p.K+g-v,alpha=.08,hatch='///',label='certified gap above')
axes[1].axhline(p.K+B-g+v,color='gray',ls=':');axes[1].axhline(p.K+g-v,color='gray',ls=':')
axes[1].set_xlim(0,1);axes[1].set_xticks([])
axes[1].set_ylabel('Stiffness eigenvalue [N/m]')
axes[1].set_ylim(p.K+B-g-.3,p.K+g+.2)
axes[1].set_title('Global edge-to-bulk interval separation')
axes[1].legend(fontsize=7,loc='upper left')
fig.tight_layout();fig.savefig(ROOT/'figures'/'fig2_spectra_gap.pdf',bbox_inches='tight')
fig.savefig(ROOT/'figures'/'fig2_spectra_gap.png',dpi=180,bbox_inches='tight');plt.close(fig)

# Fig 3: independent 3D vector FE evidence plus/- and refinement
fig,axes=plt.subplots(1,2,figsize=(10.4,4.2))
for idx,sol in enumerate(fems):
    x=range(10)
    axes[0].plot(x,sol['odd']['omega_sq'][:10],marker='o',ms=3,label=f'N={sol["mesh"]["N"]}, M={sol["mesh"]["M"]}')
axes[0].axhline(.2,ls=':',color='gray',label='foundation baseline')
axes[0].set_title('3D FEM antiperiodic squared eigenfrequencies')
axes[0].set_xlabel('ascending modal index');axes[0].set_ylabel('$\\omega^2$ [s$^{-2}$]');axes[0].legend(fontsize=8)
ns=[x['mesh']['N'] for x in fems]; spl=[x['lowest_odd_minus_even_omega_sq'] for x in fems]
axes[1].plot(ns,spl,marker='s');axes[1].set_xlabel('Toroidal axial mesh sections $N$')
axes[1].set_ylabel('lowest odd-even $\\Delta\\omega^2$ [s$^{-2}$]')
axes[1].set_title('3D FEM sector splitting (different meshes)')
fig.tight_layout();fig.savefig(ROOT/'figures'/'fig3_fem_3d.pdf',bbox_inches='tight')
fig.savefig(ROOT/'figures'/'fig3_fem_3d.png',dpi=180,bbox_inches='tight');plt.close(fig)

# Fig 4: simulated manufactured error and robust mode amplitude
omega=np.sqrt(lam/p.m);eta_=eta
freqs=np.linspace(omega-.13,omega+.13,65)
# analytical ideal modal response and defect bound plotted (not empirical device measurement)
G0f=1/np.sqrt((lam-p.m*freqs**2)**2+eta_**2)
Gtop=G0f+gaus['high_probability_operator_error_bound_N_per_m']/(eta_*(eta_-gaus['high_probability_operator_error_bound_N_per_m']))
Glow=np.maximum(0,G0f-gaus['high_probability_operator_error_bound_N_per_m']/(eta_*(eta_-gaus['high_probability_operator_error_bound_N_per_m'])))
fig,ax=plt.subplots(figsize=(7,4.4))
ax.plot(freqs,G0f,label='ideal matched-mode transfer')
ax.fill_between(freqs,Glow,Gtop,alpha=.2,label='rigorous Gaussian-event enclosure')
ax.axvline(omega,color='gray',ls=':')
ax.set_xlabel('$\\omega$ [rad/s]');ax.set_ylabel('$|H|$ [m/N]');ax.set_title('Damped modal transfer: finite-network bound')
ax.legend();fig.tight_layout();fig.savefig(ROOT/'figures'/'fig4_transmission_bounds.pdf',bbox_inches='tight')
fig.savefig(ROOT/'figures'/'fig4_transmission_bounds.png',dpi=180,bbox_inches='tight');plt.close(fig)

output={'model_parameters':p.__dict__,'network_dim':p.dim,'network_nnz':K.nnz,
        'analytic':{'bandwidth_N_per_m':p.bandwidth,'radial_bulk_gap_N_per_m':p.radial_gap,
          'center_coupling_norm_N_per_m':p.center_norm,'global_edge_bulk_gap_lower_N_per_m':gapbound,
          'twisted_edge_eigenvalue_N_per_m':lam,'untwisted_edge_eigenvalue_N_per_m':lamunt,
          'exact_edge_eigenvector_residual_N_per_m':resid,'untwisted_residual_N_per_m':residunt,
          'radial_amplitude_ratio':p.rho,'localization_length_radial_pitches':2/np.log(p.t2/p.t1),
          'nearby_computed_eigenvalues_N_per_m':valcalc.tolist()},
        'certified_intervals':interval,
        'bulk_t3_three_dimensional_periodic':verify_bulk_t3(),
        'gaussian':gaus,
        'transfer':{'eta_N_per_m':eta,'omega_rad_per_s':omega,'ideal_matched_real':Gideal.real,
            'ideal_matched_imag':Gideal.imag,'sample_matched_real':Gman.real,'sample_matched_imag':Gman.imag,
            'ideal_cross_parity_amplitude':abs(Gcross_ideal),'sample_cross_parity_amplitude':abs(Gcross),
            'Gaussian_high_probability_matched_transfer_abs_error_bound':gaus['high_probability_operator_error_bound_N_per_m']/(eta*(eta-gaus['high_probability_operator_error_bound_N_per_m']))},
        'fem_3d_vector_elasticity':fems,
        'claims_limitations':'FEM entries are floating-point numerical checks, NOT interval-certified continuous PDE eigenvalues. No experimental device measurements.'}
(ROOT/'results'/'results.json').write_text(json.dumps(output,indent=2,ensure_ascii=False))
print('SUMMARY',json.dumps({k:output['analytic'][k] for k in ['twisted_edge_eigenvalue_N_per_m','untwisted_edge_eigenvalue_N_per_m','global_edge_bulk_gap_lower_N_per_m','exact_edge_eigenvector_residual_N_per_m']},indent=2))
print('All reports and four figures saved to',ROOT)
