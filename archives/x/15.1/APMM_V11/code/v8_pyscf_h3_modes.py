#!/usr/bin/env python3
"""Source-equivalent local reproducer of external GitHub benchmark; not executed locally."""
import json,platform,numpy as np,scipy,pyscf
from pyscf import gto,scf,fci
print(json.dumps(dict(python=platform.python_version(),pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__)),flush=True)
a=1.65
xyz=np.array([[-a/2,0,0],[a/2,0,0],[0,np.sqrt(3)*a/2,0]])
xyz-=xyz.mean(axis=0)
e1=xyz/a
e2=xyz@np.diag([1,-1,0])/a
e3=xyz@np.array([[0,1,0],[1,0,0],[0,0,0]])/a
Q=np.stack([e1.ravel(),e2.ravel(),e3.ravel()]);assert np.max(abs(Q@Q.T-np.eye(3)))<1e-12
def run(r,basis):
    mol=gto.M(atom=[('H',tuple(x)) for x in r],basis=basis,charge=1,unit='Bohr',verbose=0)
    mf=scf.RHF(mol).run(conv_tol=1e-12);assert mf.converged
    ci=fci.FCI(mf);ci.conv_tol=1e-11
    energy,vec=ci.kernel();assert ci.converged
    dm=mf.mo_coeff@ci.make_rdm1(vec,mol.nao_nr(),mol.nelec)@mf.mo_coeff.T
    dip=np.sum(r,axis=0)-np.einsum('xij,ji->x',mol.intor('int1e_r',comp=3),dm)
    return float(energy),dip
for basis in ('cc-pvdz','aug-cc-pvdz','cc-pvtz'):
    E0,d0=run(xyz,basis)
    for h in (.02,.01):
        rows=[]
        for mode,v in [('breathing',e1),('shear1',e2),('shear2',e3)]:
            ep,dp=run(xyz+h*v,basis);em,dm=run(xyz-h*v,basis)
            k=(ep+em-2*E0)/h**2;grad=(ep-em)/(2*h);derivative=(dp-dm)/(2*h);assert k>0
            omega=np.sqrt(k/1836.15267343);moment2=np.dot(derivative,derivative)/(2*1836.15267343*omega)
            A=4/3*(1/137.035999177)**3*omega**3*moment2/2.4188843265864e-17
            rows.append(dict(mode=mode,k_Eh_per_bohr2=k,gradient=grad,dipole_derivative=derivative.tolist(),wavenumber_cm=omega*219474.6313632,harmonic_A_s=A))
        print(json.dumps(dict(kind='h3plus_modes',basis=basis,side_bohr=a,step_bohr=h,E0=E0,dipole0=d0.tolist(),rows=rows)),flush=True)
