"""Public scalar PBE zone-center Se displacement reference in a moving AO basis.
No SOC, cavity, structural relaxation, finite-q EPC or Tc prediction."""
import sys,json,pathlib, numpy as np, scipy,pyscf
from pyscf import lib
from pyscf.pbc import gto,dft,scf
from pyscf.pbc.gto.cell import intor_cross
lib.num_threads(2)
mesh=int(sys.argv[1]);delta=float(sys.argv[2]);out=pathlib.Path("outputs");out.mkdir(exist_ok=True)
def make_cell(delta):
    a=3.45;c=18.;z=1.67+delta
    cell=gto.Cell();cell.a=np.array([[a,0,0],[-a/2,a*np.sqrt(3)/2,0],[0,0,c]])
    p=np.array([2/3,1/3,0])@cell.a
    cell.atom=[("Nb",(0,0,c/2)),("Se",(p[0],p[1],c/2+z)),("Se",(p[0],p[1],c/2-z))]
    cell.unit="Angstrom";cell.basis="gth-szv-molopt-sr";cell.pseudo="gth-pbe";cell.spin=0
    cell.mesh=[mesh,mesh,2*mesh];cell.precision=1e-8;cell.verbose=0;cell.build()
    return cell
cell=make_cell(delta);ref=make_cell(0.)
kpts=cell.make_kpts([2,2,1]);mf=dft.KUKS(cell,kpts=kpts);mf.xc="pbe";mf.conv_tol=1e-9;mf.max_cycle=60
mf=mf.multigrid_numint();mf=scf.addons.smearing_(mf,sigma=.01,method="fermi",fix_spin=False)
env=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,pyscf=pyscf.__version__,mesh=mesh,delta_A=delta)
print("ENV",json.dumps(env),flush=True)
energy=mf.kernel()
S=np.asarray(mf.get_ovlp());S0=np.asarray(ref.pbc_intor("int1e_ovlp",hermi=1,kpts=kpts))
X=np.asarray(intor_cross("int1e_ovlp",ref,cell,kpts=kpts))
C=np.asarray(mf.mo_coeff);E=np.asarray(mf.mo_energy);occ=np.asarray(mf.mo_occ)
SC=S[None,...]@C
F=(SC*E[...,None,:])@SC.conj().swapaxes(-1,-2)
ortho=float(np.max(np.abs(C.conj().swapaxes(-1,-2)@SC-np.eye(C.shape[-1]))))
row=dict(environment=env,kmesh=[2,2,1],basis=cell.basis,converged=bool(mf.converged),energy_Eh=float(energy),free_energy_Eh=float(mf.e_free),entropy=float(mf.entropy),occupation_sum_per_cell=float(occ.sum()/len(kpts)),nao=cell.nao_nr(),orthogonality_residual=ortho,cross_overlap_shape=list(X.shape))
np.savez_compressed(out/"ao_data.npz",S=S,S0=S0,X=X,C=C,E=E,occ=occ,F=F,kpts=kpts,delta=delta,mesh=mesh)
(out/"summary.json").write_text(json.dumps(row,indent=2))
print("AO_RESULT",json.dumps(row),flush=True)
assert mf.converged and abs(row["occupation_sum_per_cell"]-25)<1e-7 and ortho<1e-8
