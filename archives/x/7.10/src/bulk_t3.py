#!/usr/bin/env python3
"""T^3 3D cubic periodic passive two-channel spring network with one crossed seam.
Explicit Bloch prediction and full-matrix numerical vector residual.
"""
import numpy as np
from scipy.sparse import coo_matrix

def build_t3(Nx=10,Ny=6,Nz=4,twist=True,kx=0.30,ky=0.20,kz=0.10,kp=0.05,kground=0.0):
    d=2*Nx*Ny*Nz
    def idx(x,y,z,l): return (((x*Ny+y)*Nz+z)*2+l)
    rows=[];cols=[];data=[]
    def spring(a,b,k):
        for r,c,v in [(a,a,k),(b,b,k),(a,b,-k),(b,a,-k)]:
            rows.append(r);cols.append(c);data.append(v)
    for x in range(Nx):
        for y in range(Ny):
            for z in range(Nz):
                for l in (0,1):
                    i=idx(x,y,z,l)
                    rows.append(i);cols.append(i);data.append(kground)
                    spring(i,idx((x+1)%Nx,y,z,(1-l) if (twist and x==Nx-1) else l),kx)
                    spring(i,idx(x,(y+1)%Ny,z,l),ky)
                    spring(i,idx(x,y,(z+1)%Nz,l),kz)
                spring(idx(x,y,z,0),idx(x,y,z,1),kp)
    return coo_matrix((data,(rows,cols)),shape=(d,d)).tocsr()

def exact_mode(Nx=10,Ny=6,Nz=4,twist=True,kx=0.30,ky=0.20,kz=0.10,kp=0.05,kground=0.0,nx=0,ny=1,nz=1,parity=-1):
    qx=(2*nx+(1 if (twist and parity==-1) else 0))*np.pi/Nx
    qy=2*np.pi*ny/Ny
    qz=2*np.pi*nz/Nz
    u=np.zeros(2*Nx*Ny*Nz,dtype=complex)
    for x in range(Nx):
        for y in range(Ny):
            for z in range(Nz):
                for l in (0,1):
                    phase=np.exp(1j*(qx*x+qy*y+qz*z))
                    u[(((x*Ny+y)*Nz+z)*2+l)]=phase*(1 if l==0 else parity)/np.sqrt(2*Nx*Ny*Nz)
    lam=kground+4*kx*np.sin(qx/2)**2+4*ky*np.sin(qy/2)**2+4*kz*np.sin(qz/2)**2+(1-parity)*kp
    return u,lam

def verify():
    K=build_t3();u,lam=exact_mode()
    Ku=K@u
    return {'dim':K.shape[0],'nnz':K.nnz,'twisted_odd_lambda_N_per_m':lam,
            'exact_mode_residual_N_per_m':float(np.linalg.norm(Ku-lam*u)),
            'untwisted_mode_lambda_N_per_m':exact_mode(twist=False)[1],
            'analytic_lower_odd_N_per_m':2*0.05+4*0.3*np.sin(np.pi/(2*10))**2}
if __name__=='__main__':
    import json;print(json.dumps(verify(),indent=2))
