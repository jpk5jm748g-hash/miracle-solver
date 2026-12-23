# V7 vertical excited-state spectrum; not a spin-orbit or ISC rate calculation.
import sys,subprocess,importlib.util,json,numpy as np
for p in ['pyscf','rdkit']:
    if importlib.util.find_spec(p) is None:
        subprocess.run([sys.executable,'-m','pip','install',p,'--disable-pip-version-check','--retries','0','--timeout','10','-q'],check=True,timeout=90)
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto,dft,lib
lib.num_threads(2)
m=Chem.AddHs(Chem.MolFromSmiles('CC(C)(C)C(=O)C(C)(C)C'))
assert AllChem.EmbedMolecule(m,randomSeed=1729)==0
AllChem.UFFOptimizeMolecule(m,maxIters=1000)
xyz=m.GetConformer().GetPositions();sy=[a.GetSymbol() for a in m.GetAtoms()]
mol=gto.M(atom=list(zip(sy,xyz)),basis='def2-svp',spin=0,verbose=0)
mf=dft.RKS(mol).density_fit();mf.xc='PBE0';mf.grids.level=2;mf.conv_tol=1e-9
E=mf.kernel()
print('RESULT '+json.dumps(dict(kind='ground',energy_hartree=E,converged=bool(mf.converged),geometry_angstrom=xyz.tolist(),symbols=sy)),flush=True)
for singlet in [True,False]:
    td=mf.TDA();td.singlet=singlet;td.nstates=3;td.conv_tol=1e-6
    en,xy=td.kernel()
    rec=dict(kind='TDA',singlet=singlet,energy_eV=(np.asarray(en)*27.211386245988).tolist(),converged=np.asarray(td.converged,dtype=bool).tolist())
    if singlet: rec['oscillator_strength']=td.oscillator_strength().tolist()
    print('RESULT '+json.dumps(rec),flush=True)
