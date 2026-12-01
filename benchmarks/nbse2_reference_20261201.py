"""Public standard scalar-relativistic normal-state DFT reference, no cavity.
Illustrative unrelaxed 1H geometry, not an experimental device or a Tc prediction.
"""
import sys,json,numpy as np,pyscf
from pyscf.pbc import gto,dft,scf
from pyscf import lib
lib.num_threads(2)
print("ENV",sys.version,pyscf.__version__,np.__version__,flush=True)
for mesh,kmesh,basis in [(48,[2,2,1],"gth-szv-molopt-sr"),(64,[2,2,1],"gth-szv-molopt-sr"),(48,[2,2,1],"gth-dzvp-molopt-sr")]:
    try:
        a=3.45; c=18.; z=1.67
        cell=gto.Cell()
        cell.a=np.array([[a,0,0],[-a/2,a*np.sqrt(3)/2,0],[0,0,c]])
        p=np.array([2/3,1/3,0])@cell.a
        cell.atom=[("Nb",(0,0,c/2)),("Se",(p[0],p[1],c/2+z)),("Se",(p[0],p[1],c/2-z))]
        cell.unit="Angstrom";cell.basis=basis;cell.pseudo="gth-pbe"
        cell.spin=int(np.prod(kmesh)%2);cell.mesh=[mesh,mesh,2*mesh];cell.precision=1e-7;cell.verbose=0
        cell.build()
        k=cell.make_kpts(kmesh)
        mf=dft.KUKS(cell,kpts=k);mf.xc="pbe";mf.conv_tol=1e-7;mf.max_cycle=45
        mf=scf.addons.smearing_(mf,sigma=.01,method="fermi",fix_spin=False)
        energy=mf.kernel()
        occ=np.asarray(mf.mo_occ);e=np.asarray(mf.mo_energy);mu=mf.smearing_method
        print("NBSE2",json.dumps(dict(basis=basis,mesh=np.asarray(cell.mesh).tolist(),kmesh=kmesh,a_A=a,c_A=c,se_height_A=z,nelectron=cell.nelectron,nao=cell.nao_nr(),converged=bool(mf.converged),energy_Eh=float(energy),free_energy_Eh=float(mf.e_free),entropy=float(mf.entropy),partial_occupations=int(np.count_nonzero((occ>.01)&(occ<.99))),occupation_sum_per_cell=float(occ.sum()/len(k)),min_energies_Eh=e.min(axis=-1).tolist(),max_energies_Eh=e.max(axis=-1).tolist(),frontier_Eh=e[...,max(0,cell.nelectron//2-2):cell.nelectron//2+3].tolist())),flush=True)
    except Exception as ex:
        print("NBSE2_ERROR",repr(ex),flush=True)
