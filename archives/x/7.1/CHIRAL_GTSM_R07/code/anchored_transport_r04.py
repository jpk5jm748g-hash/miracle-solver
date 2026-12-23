"""Molecular-anchored surrogate, not actual contact parameterization.
Use R03 one-electron SOC and R04 sorted spin-free orbital energies for the SAME
public geometry/basis. The R03 MO phase convention defines the synthetic contacts.
No MP2 self-energy, phonon, actual lead geometry or prediction of experimental CISS.
"""
from pathlib import Path
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; X=ROOT/'external';V=ROOT/'verification';F=ROOT/'figures'
raw=json.loads((X/'soc_result_excerpt.json').read_text())['results'][0]; ext=json.loads((X/'r04_github_results.json').read_text()); e=np.array(ext['mp2'][0]['frontier_energies']);assert raw['frontier_indices_zero_based']==ext['mp2'][0]['frontier_indices']
A=np.array(raw['frontier_SOC_real'])+1j*np.array(raw['frontier_SOC_imag']); Z=np.zeros((4,4)); I4=np.eye(4); J=np.block([[Z,I4],[-I4,Z]]); U=np.block([[Z,I4],[I4,Z]])
# Exact algebraic symmetry projection of rounded input; report the numerical correction.
Aher=(A+A.conj().T)/2; A0=(Aher+J@Aher.conj()@J.conj().T)/2; h0=np.diag(np.tile(e,2)); H=h0+A0; HM=U@H@U.conj().T
# Orthogonal Hadamard orbital mixing, with artificial contacts in this basis.
O=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]],float)/2
# Convert spin-major central ordering to interleaved lead channel ordering.
W0=np.block([[O,Z],[Z,O]])[:,[0,4,1,5,2,6,3,7]]; gamma=.025; W=np.sqrt(gamma)*W0; Jlead=np.kron(np.eye(4),np.array([[0,1],[-1,0]])); zz=np.diag([1.,-1.])
energies=np.linspace(-.5,.25,1501); records=[]; worst=dict(unitary=0.,reciprocity=0.,mirror=0.,zero_soc=0.,cap=0.); fig,axes=plt.subplots(2,1,figsize=(6.7,5.4),sharex=True,layout='constrained')
def scatter(h,E):return np.eye(8)-1j*W.conj().T@np.linalg.solve(E*np.eye(8)-h+1j*gamma/2*np.eye(8),W)
def ob(S,m):
 t=S[2*m:,:2*m];Q=t@t.conj().T;g=float(np.trace(Q).real);s=float(np.trace(np.kron(np.eye(4-m),zz)@Q).real);return g,s,s/g if g>1e-14 else 0.
for m in [1,2,3]:
 n=4-m; vals=[]
 for E in energies:
  S=scatter(H,E); Sm=scatter(HM,E); S0=scatter(h0,E);g,s,p=ob(S,m);gm,sm,pm=ob(Sm,m);g0,s0,p0=ob(S0,m)
  worst['unitary']=max(worst['unitary'],float(np.linalg.norm(S@S.conj().T-np.eye(8),2)));worst['reciprocity']=max(worst['reciprocity'],float(np.linalg.norm(S-Jlead@S.T@Jlead.conj().T,2)))
  worst['mirror']=max(worst['mirror'],abs(g-gm),abs(p+pm));worst['zero_soc']=max(worst['zero_soc'],abs(p0));worst['cap']=max(worst['cap'],abs(s)-min(g,2*n-g,n-n%2))
  vals.append((float(E),g,s,p))
 vals=np.array(vals);i=int(np.argmax(abs(vals[:,3])));j=int(np.argmax(abs(vals[:,2])));records.append(dict(m=m,n=n,max_abs_P_sample=float(abs(vals[i,3])),E_at_max_abs_P=float(vals[i,0]),g_at_max_abs_P=float(vals[i,1]),max_abs_spin_sample=float(abs(vals[j,2])),E_at_max_abs_spin=float(vals[j,0]),P_at_max_abs_spin=float(vals[j,3])))
 axes[0].plot(energies,vals[:,1],label=f'{m}→{n} orbitals');axes[1].plot(energies,vals[:,3]*100,label=f'{m}→{n}')
axes[0].set(ylabel='Dimensionless conductance');axes[1].set(xlabel='Energy (Ha)',ylabel='Excess spin polarization (%)');axes[0].legend(fontsize=8)
for ax in axes:ax.grid(alpha=.25)
fig.savefig(F/'anchored_transport_r04.pdf');plt.close(fig)
assert max(worst.values())<1e-9
out=dict(model='four frontier orbital molecular-anchored surrogate, Hadamard normal contacts, not material prediction',gamma_Ha=gamma,points_per_case=len(energies),SOC_symmetrization_error_Ha=float(np.linalg.norm(A-A0,2)),SOC_norm_Ha=float(np.linalg.norm(A0,2)),frontier_energies_Ha=e.tolist(),records=records,residuals=worst)
(V/'r04_anchored_transport.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
# Optical plot, no absolute CD intensity inferred from operator convention.
a,b=ext['tda']; q=np.array(a['dipole_pseudoscalar']);r=np.array(b['dipole_pseudoscalar']); D=np.array(a['electric_moment']);M=np.array(a['imag_magnetic_moment']);err=float(np.max(abs(np.einsum('ij,ij->i',D,M)-q)));assert err<1e-13
fig,ax=plt.subplots(2,1,figsize=(6.7,5),sharex=True,layout='constrained');ee=np.array(a['energy']);ax[0].stem(ee,a['oscillator_strength'],basefmt=' ');ax[0].set(ylabel='Oscillator strength');ax[1].stem(ee,q,linefmt='C0-',markerfmt='C0o',basefmt=' ',label='Mirror +');ax[1].stem(ee,r,linefmt='C1-',markerfmt='C1s',basefmt=' ',label='Mirror −');ax[1].axhline(0,color='k',lw=.5);ax[1].set(xlabel='Excitation energy (Ha)',ylabel='Dipole pseudoscalar (code a.u.)');ax[1].legend(fontsize=8)
fig.savefig(F/'optical_r04.pdf');plt.close(fig)
