"""Public reference calculations, for authorized external runner only.
This standalone reconstruction uses the exact input choices from the two
committed public GitHub workflows. Do not confuse it with convergence certification.
Actual immutable workflow URLs/commit identifiers are in github_results.json.
"""
import argparse, json, platform
import numpy as np
import pyscf
from pyscf.pbc import gto, scf, dft

def hf():
    cell=gto.M(atom='C 0 0 0; C 0.8917 0.8917 0.8917',a=[[0,1.7834,1.7834],[1.7834,0,1.7834],[1.7834,1.7834,0]],pseudo='gth-pade',basis='gth-szv',verbose=4)
    mf=scf.KRHF(cell,kpts=cell.make_kpts([2,2,2])); mf.conv_tol=1e-9
    e=float(mf.kernel()); ref=-10.9308552994574
    result=dict(pyscf=pyscf.__version__,python=platform.python_version(),converged=bool(mf.converged),energy_Ha_per_cell=e,reference=ref,abs_deviation_Ha=abs(e-ref))
    assert mf.converged and abs(e-ref)<2e-4,result
    return result

def pbe():
    rows=[]
    for scale in [1.,.9]:
        cell=gto.M(atom=[('C',[0,0,0]),('C',[.8917*scale]*3)],a=scale*np.array([[0,1.7834,1.7834],[1.7834,0,1.7834],[1.7834,1.7834,0]]),pseudo='gth-pbe',basis='gth-szv',mesh=[27,27,27],verbose=4)
        mf=dft.KRKS(cell,kpts=cell.make_kpts([2,2,2])); mf.xc='pbe'; mf.conv_tol=1e-8
        e=float(mf.kernel()); eps=np.asarray(mf.mo_energy); occ=np.asarray(mf.mo_occ)
        gap=float(np.min(eps[occ<1e-8])-np.max(eps[occ>1.99]))
        rows.append(dict(scale=scale,volume_bohr3=float(cell.vol),energy_Ha=e,ks_sample_gap_Ha=gap,converged=bool(mf.converged)))
        assert mf.converged and np.isfinite(e)
    return dict(pyscf=pyscf.__version__,python=platform.python_version(),rows=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('method',choices=['hf','pbe']);args=p.parse_args()
    print(json.dumps(hf() if args.method=='hf' else pbe(),indent=2))
