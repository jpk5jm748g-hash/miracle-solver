#!/usr/bin/env python3
"""Independent diagnostic discretization of the outgoing volume Maxwell equation.
Point-dipole midpoint voxels, static cubic self term, radiation reaction self term.
Grid convergence and discrete residuals are NOT continuum error certificates.
"""
import numpy as np
from scipy.fft import fftn,ifftn,next_fast_len
from scipy.sparse.linalg import LinearOperator,gmres
import json
from pathlib import Path
K=2*np.pi/520.9; CHI=(.62+2.081j)**2-1; LOSS=-np.imag(1/CHI)
R,A,B=12.,4.,2.; V=2*np.pi**2*R*A*B; rv=(3*V/(4*np.pi))**(1/3)

def setup(h):
    m=int(np.ceil(17/h)); n=2*m+1; N=next_fast_len(2*n-1)
    ii=np.arange(N); x=np.where(ii<=n-1,ii,ii-N)*h
    X=np.meshgrid(x,x,x,indexing='ij',sparse=True); rad2=sum(t*t for t in X); r=np.sqrt(rad2); r[0,0,0]=1.; u=[v/r for v in X]; kr=K*r
    pre=h**3*np.exp(1j*kr)/(4*np.pi*r**3); diag=(kr*kr+1j*kr-1); dyad=(-kr*kr-3j*kr+3)
    kernels={}
    for i in range(3):
        for j in range(i,3):
            G=pre*((diag if i==j else 0)+dyad*u[i]*u[j]);G[0,0,0]=(-1/3+1j*K**3*h**3/(6*np.pi)) if i==j else 0
            kernels[i,j]=fftn(G,workers=2)
    xyz=np.meshgrid(np.arange(-m,m+1)*h,np.arange(-m,m+1)*h,np.arange(-m,m+1)*h,indexing='ij');return xyz,kernels,n,N

def solve(h,xyz,kernels,n,N,name):
    x,y,z=xyz; rho=np.hypot(x,y); ph=np.arctan2(y,x); u=rho-R
    if name.startswith('twist'):
        t=int(name[-1])*ph/2; U=np.cos(t)*u+np.sin(t)*z; W=-np.sin(t)*u+np.cos(t)*z; mask=(U/A)**2+(W/B)**2<=1
    elif name=='torus': mask=u*u+z*z<=A*B
    elif name=='sphere': mask=x*x+y*y+z*z<=rv*rv
    elif name=='cubic_cluster':
        rr=rv/2; mask=(np.abs(x)-5)**2+(np.abs(y)-5)**2+(np.abs(z)-5)**2<=rr**2
    else: raise ValueError(name)
    idx=np.where(mask); M=len(idx[0]); inc=np.zeros((3,M),complex);inc[0]=np.exp(1j*K*z[idx]); shape=(N,N,N)
    def mv(v):
        pol=v.reshape(3,M); src=np.zeros((3,)+shape,complex);src[:,idx[0],idx[1],idx[2]]=pol
        ft=fftn(src,axes=(1,2,3),workers=2); out=np.empty((3,M),complex)
        for i in range(3):
            g=sum(kernels[min(i,j),max(i,j)]*ft[j] for j in range(3)); out[i]=ifftn(g,workers=2)[idx]
        return (pol/CHI-out).ravel()
    op=LinearOperator((3*M,3*M),matvec=mv,dtype=complex); sol,info=gmres(op,inc.ravel(),rtol=1e-8,atol=0,restart=60,maxiter=10); p=sol.reshape(3,M)
    residual=np.linalg.norm(mv(sol)-inc.ravel())/np.sqrt(M)
    ab=LOSS*np.sum(abs(p)**2)/M; ex=np.imag(np.vdot(inc,p))/M
    assert info==0 and residual<1e-7 and ab>=0
    return {'shape':name,'mesh_nm':h,'voxels':M,'voxel_volume_nm3':M*h**3,'target_volume_nm3':V,'sigma_abs_over_kV_voxel':float(ab),'sigma_ext_over_kV_voxel':float(ex),'sigma_sca_by_difference':float(ex-ab),'relative_discrete_residual':float(residual),'continuum_certified':False}

def main():
    out=[]
    for h in [2.,1.5,1.]:
        s=setup(h)
        for name in ['sphere','twist0','twist1','twist2','torus','cubic_cluster']:
            row=solve(h,*s,name);out.append(row);print(h,name,row['voxels'],row['sigma_abs_over_kV_voxel'],row['relative_discrete_residual'],flush=True)
        del s
    Path(__file__).resolve().parents[1].joinpath('verification','r3_geometry.json').write_text(json.dumps({'scope':'diagnostic voxelized outgoing Maxwell integral-equation solutions; no continuum residual certification; no chemical ranking; cluster is finite not infinite T3 slab','rows':out},indent=2)+'\n')
if __name__=='__main__':main()
