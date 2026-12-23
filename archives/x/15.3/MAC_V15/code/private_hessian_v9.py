"""Private reaction-specific handoff. NOT executed in V9.
Run only in authorized private environment within verified free allowance.
Projected endpoint Hessian diagnostics; not a TS search or rigorous DFT error certificate.
"""
from pathlib import Path
import json, numpy as np
import pyscf
from pyscf import gto, dft, lib
from pyscf.geomopt import geometric_solver
root=Path(__file__).resolve().parents[1]
record=json.loads((root/'results/deepnote_recovered_v8.json').read_text())['optimized_endpoint']
lib.num_threads(2)

def mf_for(mol,eps):
    mf=dft.UKS(mol).density_fit();mf.xc='PBE0';mf.grids.level=3;mf.conv_tol=1e-10;mf.max_cycle=100
    if eps is not None:
        mf=mf.ddCOSMO();mf.with_solvent.eps=eps
    return mf

def stationary_geometry(eps):
    mol=gto.M(atom=list(zip(record['symbols'],record['coords_angstrom'])),unit='Angstrom',basis='def2-svp',spin=1,verbose=0)
    mf=mf_for(mol,eps)
    ok,opt=geometric_solver.kernel(mf,maxsteps=100,convergence_grms=1e-5,convergence_gmax=3e-5)
    if not ok: raise RuntimeError('Geometry not converged')
    return opt

def calc_grad(mol,eps):
    f=mf_for(mol,eps);E=f.kernel()
    if not f.converged: raise RuntimeError('SCF not converged')
    grad=f.nuc_grad_method().kernel()
    return E,grad.ravel(),float(f.spin_square()[0])

def projected_hessian(mol,H):
    mass=np.asarray(mol.atom_mass_list(),float);x=mol.atom_coords();x=x-np.average(x,axis=0,weights=mass)
    rt=[]
    for axis in np.eye(3):
        rt.append((np.sqrt(mass)[:,None]*axis).ravel())
        rt.append((np.sqrt(mass)[:,None]*np.cross(axis,x)).ravel())
    u,s,_=np.linalg.svd(np.array(rt).T,full_matrices=True)
    rank=int(np.sum(s>1e-10*s[0]));v=u[:,rank:];m=np.repeat(np.sqrt(mass),3)
    Hm=H/np.outer(m,m);return rank,np.linalg.eigvalsh(v.T@((Hm+Hm.T)/2)@v)

def central_diff(mol,eps,h):
    x=mol.atom_coords();n=x.size;H=np.zeros((n,n))
    for j in range(n):
        vals=[]
        for sign in [-1,1]:
            y=x.copy().ravel();y[j]+=sign*h
            m=mol.copy();m.set_geom_(y.reshape(x.shape),unit='Bohr')
            vals.append(calc_grad(m,eps)[1])
        H[:,j]=(vals[1]-vals[0])/(2*h)
    return H
if __name__=='__main__':
    out=[]
    for eps in [None,1.99]:
        mol=stationary_geometry(eps);E,g,s2=calc_grad(mol,eps)
        H1=central_diff(mol,eps,0.002);H2=central_diff(mol,eps,0.001)
        rank,eig=projected_hessian(mol,H2);_,eig1=projected_hessian(mol,H1)
        out.append(dict(eps=eps,energy_hartree=E,gradient_rms=float(np.sqrt(np.mean(g*g))),spin_squared=s2,rigid_mode_rank=rank,projected_eigenvalues=eig.tolist(),step_halving_eigenvalue_change=float(np.max(np.abs(eig-eig1))),hessian_asymmetry=float(np.max(np.abs(H2-H2.T))),coordinates_bohr=mol.atom_coords().tolist(),pyscf=pyscf.__version__))
        print(json.dumps(out[-1]),flush=True)
    (root/'results/private_hessian_v9_output.json').write_text(json.dumps(out,indent=2)+'\n')
