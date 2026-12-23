# V7: stationary pivaloyl and a defined rigid C-C dissociation scan.
import sys, subprocess, importlib.util, json, numpy as np, os
for p in ['pyscf','rdkit','geometric']:
    if importlib.util.find_spec(p) is None:
        subprocess.run([sys.executable,'-m','pip','install',p,'--disable-pip-version-check','--retries','0','--timeout','10','-q'],check=True,timeout=90)
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto,dft,lib
from pyscf.geomopt import geometric_solver
lib.num_threads(2)
m=Chem.AddHs(Chem.MolFromSmiles('CC(C)(C)[C]=O'))
assert AllChem.EmbedMolecule(m,randomSeed=1729)==0
AllChem.UFFOptimizeMolecule(m,maxIters=1000)
symbols=[a.GetSymbol() for a in m.GetAtoms()]
coords=m.GetConformer().GetPositions()
assert symbols[1]=='C' and symbols[4]=='C' and symbols[5]=='O'
def calc(coords,eps=None):
    mol=gto.M(atom=list(zip(symbols,coords)),basis='def2-svp',spin=1,verbose=0)
    mf=dft.UKS(mol).density_fit()
    mf.xc='PBE0';mf.grids.level=2;mf.conv_tol=1e-9;mf.max_cycle=80
    if eps is not None:
        mf=mf.ddCOSMO();mf.with_solvent.eps=eps
    return mf
mf=calc(coords)
ok,opt=geometric_solver.kernel(mf,maxsteps=60,convergence_grms=3e-4,convergence_gmax=4.5e-4)
xyz=opt.atom_coords(unit='Angstrom')
mf=calc(xyz);e=mf.kernel();g=mf.nuc_grad_method().kernel()
print('RESULT '+json.dumps(dict(kind='optimized_endpoint',geometry_converged=bool(ok),scf_converged=bool(mf.converged),energy_hartree=e,spin_squared=float(mf.spin_square()[0]),gradient_rms=float(np.sqrt(np.mean(g*g))),gradient_max=float(np.max(abs(g))),symbols=symbols,coords_angstrom=xyz.tolist(),bond_A=float(np.linalg.norm(xyz[4]-xyz[1])))),flush=True)
# Rigidly translate the CO fragment along the C(tert)-C(acyl) axis; no relaxed TS claim.
d=xyz[4]-xyz[1];r=np.linalg.norm(d);unit=d/r
for dist in [r,1.9,2.15,2.4,2.8,3.3,4.0]:
    q=xyz.copy();q[[4,5]]+=(dist-r)*unit
    for eps in [None,1.99]:
        f=calc(q,eps);E=f.kernel()
        print('RESULT '+json.dumps(dict(kind='rigid_scan',distance_A=float(dist),dielectric=eps,energy_hartree=E,scf_converged=bool(f.converged),spin_squared=float(f.spin_square()[0]))),flush=True)
