import sys, subprocess, importlib.util, json, os
for package in ['pyscf','rdkit']:
    if importlib.util.find_spec(package) is None:
        p=subprocess.run([sys.executable,'-m','pip','install',package,'--disable-pip-version-check','--retries','0','--timeout','10'],capture_output=True,text=True,timeout=45)
        print(package,p.returncode,p.stdout[-1000:],p.stderr[-1000:],flush=True)
        if p.returncode: raise RuntimeError('Dependency installation failed: '+package)
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto,dft,lib
lib.num_threads(2)
species=[('ketone','CC(C)(C)C(=O)C(C)(C)C',0),('pivaloyl','CC(C)(C)[C]=O',1),('tertbutyl','C[C](C)C',1),('CO','[C-]#[O+]',0),('pivalaldehyde','CC(C)(C)C=O',0),('isobutene','C=C(C)C',0)]
for name,smi,spin in species:
    m=Chem.AddHs(Chem.MolFromSmiles(smi))
    if AllChem.EmbedMolecule(m,randomSeed=1729)!=0: raise RuntimeError(name)
    AllChem.UFFOptimizeMolecule(m,maxIters=1000)
    pos=m.GetConformer().GetPositions()
    mol=gto.M(atom=[(a.GetSymbol(),tuple(pos[a.GetIdx()])) for a in m.GetAtoms()],basis='def2-svp',spin=spin,verbose=0)
    mf=(dft.UKS(mol) if spin else dft.RKS(mol))
    mf.xc='PBE0';mf.grids.level=2;mf.conv_tol=1e-8;mf.max_cycle=80
    e=mf.kernel()
    print(json.dumps(dict(species=name,energy_hartree=e,converged=bool(mf.converged),spin=spin,geometry_angstrom=pos.tolist(),symbols=[a.GetSymbol() for a in m.GetAtoms()])),flush=True)
