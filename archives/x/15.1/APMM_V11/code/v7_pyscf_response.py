#!/usr/bin/env python3
"""Source-equivalent public standard benchmark; actual external logs in v7_github_response.json.
Requires PySCF 2.8.0, NumPy 1.26.4, SciPy 1.13.1 in separate Python 3.11 env.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ.setdefault(k,'2')
import json,platform,numpy as np,scipy,scipy.linalg as la,pyscf
from pyscf import gto,scf,fci,ao2mo
print(json.dumps(dict(python=platform.python_version(),pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__)),flush=True)
R=1.4011
for basis in ('cc-pvdz','aug-cc-pvdz','cc-pvtz'):
    mol=gto.M(atom=[('H',(0,0,-R/2)),('H',(0,0,R/2))],basis=basis,unit='Bohr',verbose=0)
    mf=scf.RHF(mol).run(conv_tol=1e-12);assert mf.converged
    ci=fci.FCI(mf);ci.conv_tol=1e-11;e,_=ci.kernel();assert ci.converged
    C=mf.mo_coeff;n=C.shape[1];I=np.eye(n);h=C.T@mf.get_hcore()@C;eri=ao2mo.restore(1,ao2mo.kernel(mol,C),n)
    H=np.kron(h,I)+np.kron(I,h)+eri.transpose(0,2,1,3).reshape(n*n,n*n)+mol.energy_nuc()*np.eye(n*n)
    ev,U=la.eigh(H);assert abs(ev[0]-e)<1e-8
    z=C.T@mol.intor('int1e_r',comp=3)[2]@C;D=np.kron(z,I)+np.kron(I,z);d=U[:,1:].T@D@U[:,0];gaps=ev[1:]-ev[0]
    print(json.dumps(dict(kind='static',basis=basis,n=n,energy=ev[0],alpha_z=2*np.sum(d*d/gaps),TRK_z=2*np.sum(d*d*gaps))),flush=True)
    de,V=la.eigh(U.T@D@U)
    for dt in (.2,.1,.05):
        T=100.;steps=round(T/dt);psi=np.zeros(n*n,complex);psi[0]=1.;phase=np.exp(-.5j*dt*(ev-ev[0]));V=V.astype(complex);VT=V.T.copy()
        for k in range(steps):
            t=(k+.5)*dt;field=.02*np.sin(np.pi*t/T)**2*np.cos(.25*t);psi=phase*(V@(np.exp(-1j*dt*field*de)*(VT@(phase*psi))))
        print(json.dumps(dict(kind='pulse',basis=basis,dt=dt,T=T,ground_probability=abs(psi[0])**2,norm_error=abs(np.vdot(psi,psi)-1))),flush=True)
