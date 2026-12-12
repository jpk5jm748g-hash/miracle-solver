"""Standard public scalar PBE frozen-displacement sensitivity test, not DFPT or a Tc prediction."""
import sys, json, pathlib, numpy as np, pyscf, scipy
from pyscf import lib
from pyscf.pbc import gto,dft,scf
lib.num_threads(2)
mesh=int(sys.argv[1]); basis="gth-szv-molopt-sr";out=pathlib.Path("outputs");out.mkdir(exist_ok=True)
env=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,pyscf=pyscf.__version__,mesh=mesh)
print("ENV",json.dumps(env),flush=True)
rows=[]
for delta in (0.,-.01,.01,-.02,.02):
    a=3.45;c=18.;z=1.67+delta
    cell=gto.Cell();cell.a=np.array([[a,0,0],[-a/2,a*np.sqrt(3)/2,0],[0,0,c]])
    p=np.array([2/3,1/3,0])@cell.a
    cell.atom=[("Nb",(0,0,c/2)),("Se",(p[0],p[1],c/2+z)),("Se",(p[0],p[1],c/2-z))]
    cell.unit="Angstrom";cell.basis=basis;cell.pseudo="gth-pbe";cell.spin=0
    cell.mesh=[mesh,mesh,2*mesh];cell.precision=1e-7;cell.verbose=0;cell.build()
    kpts=cell.make_kpts([2,2,1]);mf=dft.KUKS(cell,kpts=kpts);mf.xc="pbe";mf.conv_tol=1e-9;mf.max_cycle=60
    mf=mf.multigrid_numint()
    mf=scf.addons.smearing_(mf,sigma=.01,method="fermi",fix_spin=False)
    energy=mf.kernel();occ=np.asarray(mf.mo_occ);bands=np.asarray(mf.mo_energy)
    row=dict(delta_A=delta,mesh=list(cell.mesh),kmesh=[2,2,1],basis=basis,integrator=type(mf._numint).__name__,converged=bool(mf.converged),energy_Eh=float(energy),free_energy_Eh=float(mf.e_free),entropy=float(mf.entropy),occupation_sum_per_cell=float(occ.sum()/len(kpts)),bands_Eh=bands.tolist(),occupations=occ.tolist())
    rows.append(row);(out/f"grid{mesh}.json").write_text(json.dumps(dict(environment=env,rows=rows),indent=2))
    print("DISPLACEMENT",json.dumps(row),flush=True)
    assert mf.converged and abs(row["occupation_sum_per_cell"]-25)<1e-7
