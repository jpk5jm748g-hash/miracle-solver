"""Public NbSe2 normal-state PBE numerical-grid reference. No cavity, SOC, CDW, or Tc."""
import json,sys,numpy as np,pyscf
from pyscf import lib
from pyscf.pbc import gto,dft,scf
lib.num_threads(2)
mesh=int(sys.argv[1]);basis=sys.argv[2]
a=3.45;c=18.;z=1.67
cell=gto.Cell();cell.a=np.array([[a,0,0],[-a/2,a*np.sqrt(3)/2,0],[0,0,c]])
p=np.array([2/3,1/3,0])@cell.a
cell.atom=[("Nb",(0,0,c/2)),("Se",(p[0],p[1],c/2+z)),("Se",(p[0],p[1],c/2-z))]
cell.unit="Angstrom";cell.basis=basis;cell.pseudo="gth-pbe";cell.spin=0
cell.mesh=[mesh,mesh,mesh*2];cell.precision=1e-7;cell.verbose=0;cell.build()
kpts=cell.make_kpts([2,2,1]);mf=dft.KUKS(cell,kpts=kpts);mf.xc="pbe";mf.conv_tol=1e-7;mf.max_cycle=45
print("ENV",sys.version,pyscf.__version__,np.__version__,flush=True)
# Prefer public multigrid implementation; do not silently substitute a different method.
mf=mf.multigrid_numint()
mf=scf.addons.smearing_(mf,sigma=.01,method="fermi",fix_spin=False)
energy=mf.kernel();occ=np.asarray(mf.mo_occ)
result=dict(mesh=np.asarray(cell.mesh).tolist(),kmesh=[2,2,1],basis=basis,integrator=type(mf._numint).__name__,converged=bool(mf.converged),energy_Eh=float(energy),free_energy_Eh=float(mf.e_free),entropy=float(mf.entropy),nelectron=cell.nelectron,nao=cell.nao_nr(),occupation_sum_per_cell=float(occ.sum()/len(kpts)))
print("MG_RESULT",json.dumps(result),flush=True)
assert mf.converged and abs(result["occupation_sum_per_cell"]-25)<1e-7
