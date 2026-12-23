"""Reproduce GitHub public solver runs. Run with PySCF 2.8.0.
This standalone file combines the two inline workflow scripts. The exact
committed workflow sources are linked in github_receipts.json.
"""
import pyscf,numpy as np,json,platform
from pyscf import gto,scf
atoms=[('C',(-.5726,.4481,.4097)),('Br',(1.1957,-.1834,-.0279)),('Cl',(-1.8109,-.6845,-.0687)),('F',(-.7774,1.6418,-.2001)),('H',(-.6318,.5898,1.4868))]
scalar_rows=[]; rows=[]
for m in (1,-1):
    mol=gto.M(atom=[(s,(m*x,y,z)) for s,(x,y,z) in atoms],unit='Angstrom',basis='def2-svp',charge=0,spin=0,verbose=0)
    mf=scf.RHF(mol).x2c(); mf.conv_tol=1e-10; e=mf.kernel(); assert mf.converged
    scalar_rows.append(dict(mirror=m,total_energy_hartree=float(e),nuclear_repulsion_hartree=float(mol.energy_nuc()),nao=mol.nao_nr(),electrons=mol.nelectron,orbital_gap_hartree=float(mf.mo_energy[mol.nelectron//2]-mf.mo_energy[mol.nelectron//2-1])))
    ghf=scf.GHF(mol).x2c()
    h=ghf.get_hcore(); n=mol.nao_nr(); s=mf.get_ovlp(); ev,u=np.linalg.eigh(s); L=(u/np.sqrt(ev))@u.T
    Z=np.zeros_like(L); L2=np.block([[L,Z],[Z,L]]); h=L2@h@L2
    I=np.eye(n); O=np.zeros_like(I); J=np.block([[O,I],[-I,O]])
    scalar=(h[:n,:n]+h[n:,n:])/2; z=np.zeros_like(scalar)
    soc=h-np.block([[scalar,z],[z,scalar]])
    e=np.linalg.eigvalsh(h); es=np.linalg.eigvalsh(soc)
    tr=np.linalg.norm(h-J@h.conj()@J.T,2); pair=np.max(abs(e[::2]-e[1::2])); assert tr<1e-7 and pair<1e-7
    idx=list(range(mol.nelectron//2-2,mol.nelectron//2+2))
    C=mf.mo_coeff[:,idx]; sh=ghf.get_hcore(); sc=(sh[:n,:n]+sh[n:,n:])/2; ZZ=np.zeros_like(sc)
    so=sh-np.block([[sc,ZZ],[ZZ,sc]]); c0=np.zeros_like(C); C2=np.block([[C,c0],[c0,C]])
    f=C2.conj().T@so@C2
    rows.append(dict(mirror=m,nao=n,core_TR=float(tr),core_Kramers=float(pair),SOC_norm_hartree=float(np.max(abs(es))),frontier_SOC_norm_hartree=float(np.linalg.norm(f,2)),frontier_indices_zero_based=idx,frontier_SOC_real=f.real.tolist(),frontier_SOC_imag=f.imag.tolist(),core_spectrum=e.tolist()))
assert abs(scalar_rows[0]['total_energy_hartree']-scalar_rows[1]['total_energy_hartree'])<1e-7
delta=max(abs(np.array(rows[0]['core_spectrum'])-np.array(rows[1]['core_spectrum'])));assert delta<1e-7
print('BENCHMARK_JSON='+json.dumps(dict(pyscf=pyscf.__version__,numpy=np.__version__,python=platform.python_version(),model='spin-free X2C RHF/def2-SVP, finite basis, isolated molecule',results=scalar_rows)))
print('SOC_JSON='+json.dumps(dict(pyscf=pyscf.__version__,numpy=np.__version__,python=platform.python_version(),core_mirror_spectral_error=float(delta),results=rows)))
