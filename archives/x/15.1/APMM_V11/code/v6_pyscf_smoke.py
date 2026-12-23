"""Public GitHub Actions standard H2 benchmark, from commit be51a1c416a67d8082f5ada15359024fb5f4cf89.
Install pyscf==2.8.0 numpy==1.26.4 scipy==1.13.1; OMP/OPENBLAS/MKL threads=2.
"""
import json, platform, numpy, scipy, pyscf
from pyscf import gto, scf, fci
results=[]
for basis in ('cc-pvdz','cc-pvtz','cc-pvqz'):
    mol=gto.M(atom='H 0 0 0; H 0 0 0.74',basis=basis,unit='Angstrom',verbose=0)
    mf=scf.RHF(mol).run(conv_tol=1e-11)
    assert mf.converged
    ci=fci.FCI(mf)
    ci.conv_tol=1e-10
    e,_=ci.kernel()
    assert ci.converged and e<=mf.e_tot+1e-8
    results.append(dict(basis=basis,orbitals=mol.nao_nr(),rhf=mf.e_tot,fci=e))
print(json.dumps(dict(python=platform.python_version(),pyscf=pyscf.__version__,numpy=numpy.__version__,scipy=scipy.__version__,results=results),indent=2))
