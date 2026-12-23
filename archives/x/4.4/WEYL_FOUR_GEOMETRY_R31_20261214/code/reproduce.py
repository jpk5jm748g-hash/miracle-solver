#!/usr/bin/env python3
"""Reproducible independent numerical checks for the four-geometry Weyl manuscript.

Units: lattice constant a=1, hopping t=1, Planck constant hbar=1.
Berry convention: A=i<u|du>; therefore C=-sum arg(Wilson plaquette)/(2*pi)
when Wilson links are constructed from overlaps <u_i|u_j>.
All assertions are executable numerical checks, NOT computer-assisted general proofs.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from pathlib import Path
import numpy as np
from numpy.linalg import eigh, norm

SX=np.array([[0,1],[1,0]],dtype=complex)
SY=np.array([[0,-1j],[1j,0]],dtype=complex)
SZ=np.array([[1,0],[0,-1]],dtype=complex)
TX=(SZ-1j*SX)/2
TY=(SZ-1j*SY)/2
TZ=SZ/2
CHIM=np.array([1,-1],dtype=complex)/np.sqrt(2)


def bloch_d(kx,ky,kz):
    return np.stack(np.broadcast_arrays(np.sin(kx),np.sin(ky),
       np.cos(kx)+np.cos(ky)+np.cos(kz)-2),axis=-1)


def bloch_h(kx,ky,kz):
    d=bloch_d(kx,ky,kz)
    return d[...,0,None,None]*SX+d[...,1,None,None]*SY+d[...,2,None,None]*SZ


def berry_xy(kx,ky,kz):
    d=bloch_d(kx,ky,kz)
    dx=np.stack(np.broadcast_arrays(np.cos(kx),np.zeros_like(kx+ky+kz),-np.sin(kx)),axis=-1)
    dy=np.stack(np.broadcast_arrays(np.zeros_like(kx+ky+kz),np.cos(ky),-np.sin(ky)),axis=-1)
    return 0.5*np.sum(d*np.cross(dx,dy),axis=-1)/np.linalg.norm(d,axis=-1)**3


def berry_chern_quadrature(kz,n=200):
    ks=-np.pi+(np.arange(n)+0.5)*2*np.pi/n
    x,y=np.meshgrid(ks,ks,indexing='ij')
    f=berry_xy(x,y,kz)
    return float(2*np.pi*np.mean(f))


def normalize_overlap(a,b):
    z=np.vdot(a,b)
    if abs(z)<1e-11: raise RuntimeError('Vanishing overlap: refine mesh')
    return z/abs(z)


def fhs_chern(kz,n=31):
    ks=2*np.pi*np.arange(n)/n
    x,y=np.meshgrid(ks,ks,indexing='ij')
    hh=bloch_h(x,y,kz)
    _,vs=eigh(hh)
    u=vs[:,:,:,0]
    ux=np.zeros((n,n),complex); uy=np.zeros((n,n),complex)
    for i in range(n):
        for j in range(n):
            ux[i,j]=normalize_overlap(u[i,j],u[(i+1)%n,j])
            uy[i,j]=normalize_overlap(u[i,j],u[i,(j+1)%n])
    w=ux*np.roll(uy,-1,axis=0)/(np.roll(ux,-1,axis=1)*uy)
    return float(-np.sum(np.angle(w))/(2*np.pi))


def sphere_charge(kz0,radius=0.08,nt=130,np_=260):
    # Spherical orientation dtheta wedge dphi gives positive outward orientation.
    tt=(np.arange(nt)+0.5)*np.pi/nt
    pp=(np.arange(np_)+0.5)*2*np.pi/np_
    th,ph=np.meshgrid(tt,pp,indexing='ij')
    st,ct=np.sin(th),np.cos(th)
    sp,cp=np.sin(ph),np.cos(ph)
    qx=radius*st*cp; qy=radius*st*sp; qz=radius*ct
    kx=qx; ky=qy; kz=kz0+qz
    d=bloch_d(kx,ky,kz)
    Ddx=np.stack([np.cos(kx), np.zeros_like(kx), -np.sin(kx)],axis=-1)
    Ddy=np.stack([np.zeros_like(kx),np.cos(ky),-np.sin(ky)],axis=-1)
    Ddz=np.stack([np.zeros_like(kx),np.zeros_like(kx),-np.sin(kz)],axis=-1)
    q_th=np.stack([radius*ct*cp,radius*ct*sp,-radius*st],axis=-1)
    q_ph=np.stack([-radius*st*sp,radius*st*cp,np.zeros_like(kx)],axis=-1)
    d_th=Ddx*q_th[...,0,None]+Ddy*q_th[...,1,None]+Ddz*q_th[...,2,None]
    d_ph=Ddx*q_ph[...,0,None]+Ddy*q_ph[...,1,None]+Ddz*q_ph[...,2,None]
    fthph=0.5*np.sum(d*np.cross(d_th,d_ph),axis=-1)/np.linalg.norm(d,axis=-1)**3
    return float(np.sum(fthph)*(np.pi/nt)*(2*np.pi/np_)/(2*np.pi))


def twist_h(L,kz,thx,thy,V):
    # All twists on seam bonds; H(theta+2pi)=H(theta) literally.
    N=L*L
    H=np.zeros((2*N,2*N),complex)
    block0=(np.cos(kz)-2)*SZ
    for x in range(L):
        for y in range(L):
            i=2*(L*x+y)
            H[i:i+2,i:i+2]+=block0+V[x,y]*np.eye(2)
            for xn,yn,phase,T in [((x+1)%L,y,np.exp(1j*thx) if x==L-1 else 1.,TX),
                                    (x,(y+1)%L,np.exp(1j*thy) if y==L-1 else 1.,TY)]:
                j=2*(L*xn+yn)
                Z=phase*T
                H[i:i+2,j:j+2]+=Z
                H[j:j+2,i:i+2]+=Z.conj().T
    return H


def manybody_chern(L,kz,V,nth=15):
    N=L*L
    occ=[[None]*nth for _ in range(nth)]
    for ix in range(nth):
        for iy in range(nth):
            h=twist_h(L,kz,2*np.pi*ix/nth,2*np.pi*iy/nth,V)
            es,ev=eigh(h)
            if not (es[N-1]<0 and es[N]>0):
                raise RuntimeError('Slice zero-energy gap closed in verification run')
            occ[ix][iy]=ev[:,:N]
    ux=np.zeros((nth,nth),complex); uy=np.zeros((nth,nth),complex)
    for ix in range(nth):
        for iy in range(nth):
            ux[ix,iy]=np.linalg.det(occ[ix][iy].conj().T @ occ[(ix+1)%nth][iy])
            uy[ix,iy]=np.linalg.det(occ[ix][iy].conj().T @ occ[ix][(iy+1)%nth])
            if abs(ux[ix,iy]) <1e-12 or abs(uy[ix,iy])<1e-12:
                raise RuntimeError('Many-body overlap vanishes, refine flux mesh')
            ux[ix,iy]/=abs(ux[ix,iy]); uy[ix,iy]/=abs(uy[ix,iy])
    w=ux*np.roll(uy,-1,axis=0)/(np.roll(ux,-1,axis=1)*uy)
    return float(-np.sum(np.angle(w))/(2*np.pi))


def cross_section_residual(kx,kz,ny,nz):
    lam=2-np.cos(kx)-np.cos(kz)
    assert 0 <= lam <1, 'Outside explicit arc edge-mode domain'
    y=np.arange(ny)
    normy=np.sqrt((1-lam**2)/(1-lam**(2*ny))) if lam>0 else 1.0
    zz=np.arange(nz)
    psi=normy*(lam**y[:,None,None])*np.exp(1j*kz*zz[None,:,None]) /np.sqrt(nz)*CHIM[None,None,:]
    B=np.sin(kx)*SX+(np.cos(kx)-2)*SZ
    hpsi=np.einsum('ab,yzb->yza',B,psi)
    hpsi[:-1]+=np.einsum('ab,yzb->yza',TY,psi[1:])
    hpsi[1:]+=np.einsum('ab,yzb->yza',TY.conj().T,psi[:-1])
    hpsi[:,:-1]+=np.einsum('ab,yzb->yza',TZ,psi[:,1:])
    hpsi[:,1:]+=np.einsum('ab,yzb->yza',TZ.conj().T,psi[:,:-1])
    e=-np.sin(kx)
    resid=norm(hpsi-e*psi)
    bound=normy*lam**ny+1/np.sqrt(2*nz)
    return float(resid),float(bound),float(lam),float(e)


def optical_xx(omega,eta,n=45):
    # Kubo-Greenwood broadened delta, dimensionless sigma_xx / [e^2/(h*a)].
    # Occupied lower / empty upper at charge neutrality.
    grid=-np.pi+(np.arange(n)+0.5)*2*np.pi/n
    kx,ky,kz=np.meshgrid(grid,grid,grid,indexing='ij')
    d=bloch_d(kx,ky,kz)
    rad=np.linalg.norm(d,axis=-1)
    dhx=np.stack([np.cos(kx),np.zeros_like(kx),-np.sin(kx)],axis=-1)
    mat2=np.sum(dhx*dhx,axis=-1)-(np.sum(d*dhx,axis=-1)/rad)**2
    delta=np.exp(-0.5*((2*rad-omega)/eta)**2)/(np.sqrt(2*np.pi)*eta)
    return float(2*np.pi**2/omega*np.mean(mat2*delta))


def save_plot(fig, filepath):
    fig.savefig(filepath,dpi=185,bbox_inches='tight')
    import matplotlib.pyplot as plt
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',default=str(Path(__file__).resolve().parent.parent))
    args=parser.parse_args()
    out=Path(args.out); (out/'figures').mkdir(parents=True,exist_ok=True); (out/'data').mkdir(parents=True,exist_ok=True)
    results={}
    kz_cases=[-np.pi, -1.8, -1.4, -0.7, 0.0, 0.7, 1.4, 1.8, np.pi]
    rows=[]
    for z in kz_cases:
        if abs(np.cos(z))<1e-6:continue
        c_quad=berry_chern_quadrature(z,n=160)
        c_fhs=fhs_chern(z,n=31)
        c_expected=float(np.cos(z)>0)
        rows.append([z,c_quad,c_fhs,c_expected,abs(np.cos(z))])
        assert abs(c_fhs-c_expected)<2e-12,(z,c_fhs,c_expected)
        assert abs(c_quad-c_expected)<0.007,(z,c_quad,c_expected)
    with open(out/'data'/'chern_slices.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['kz','berry_quadrature','fhs_chern','exact','exact_half_gap']);w.writerows(rows)
    results['chern_slices']=rows
    charges=[sphere_charge(-np.pi/2),sphere_charge(np.pi/2)]
    assert abs(charges[0]-1)<1e-4 and abs(charges[1]+1)<1e-4,charges
    results['sphere_charges_numerical']=charges
    results['sphere_charges_exact']=[1,-1]
    results['chern_integrated_exact']=0.5
    # Independent numeric intrinsic Hall coefficient: integrate gauge-invariant
    # occupied-band FHS Chern numbers over 64 noncritical kz slices.
    nz_hall=64
    z_hall=-np.pi+(np.arange(nz_hall)+0.5)*2*np.pi/nz_hall
    c_hall=np.array([fhs_chern(z, n=17) for z in z_hall])
    hall_numeric=float(np.mean(c_hall))
    assert abs(hall_numeric-0.5)<1e-11, hall_numeric
    results['hall_yx_fhs_numeric_in_e2_over_ha']=hall_numeric
    results['hall_z_slices']=nz_hall
    rng=np.random.default_rng(20261112)
    L=4; sigma=0.04; delta=0.001
    V=sigma*rng.standard_normal((L,L))
    max_v=float(np.max(abs(V)))
    union_bound=sigma*np.sqrt(2*np.log(2*L*L/delta))
    assert max_v < union_bound and union_bound<1
    cz0=manybody_chern(L,0,V,nth=15)
    czpi=manybody_chern(L,np.pi,V,nth=15)
    assert abs(cz0-1)<1e-9 and abs(czpi)<1e-9, (cz0,czpi)
    results['gaussian_finite']={
      'seed':20261112,'L':L,'site_count':L*L,'sigma':sigma,'delta':delta,
      'realized_max_norm':max_v,'high_probability_bound':float(union_bound),
      'chern_at_kz_0':cz0,'chern_at_kz_pi':czpi,
      'probability_lower_bound':1-delta}
    residuals=[]
    for ny,nz in [(8,10),(16,20),(32,40),(64,80)]:
        rr,bb,ll,ee=cross_section_residual(0.,np.pi/3,ny,nz)
        assert rr <= bb + 1e-12,(ny,nz,rr,bb)
        residuals.append([ny,nz,rr,bb,ll,ee])
    results['solid_torus_residuals']=residuals
    with open(out/'data'/'solid_torus_residuals.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['Ny','Nz','actual_residual','proven_bound','lambda','edge_energy']);w.writerows(residuals)
    optical=[]
    for omega in [0.4,0.6,0.8,1.0,1.2]:
        v=optical_xx(omega,eta=0.10,n=49)
        optical.append([omega,v,omega/6])
        assert v>=0
    results['kubo_optical_eta_0p10']=optical
    with open(out/'data'/'optical_kubo.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['hbaromega_over_t','sigma_xx_in_e2_over_ha','weyl_cone_low_energy_reference']);w.writerows(optical)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11,'axes.labelsize':10,
                         'figure.figsize':(6.4,4.2),'savefig.facecolor':'white'})
    fig,ax=plt.subplots()
    z=np.linspace(-np.pi,np.pi,1201)
    ax.plot(z/np.pi,(np.cos(z)>0).astype(float),color='#17659a',lw=2,label='Exact slice Chern number')
    ax.axvline(-0.5,color='#a13a31',ls='--',lw=1);ax.axvline(0.5,color='#a13a31',ls='--',lw=1)
    ax.plot([-0.5,0.5],[1,0],'o',alpha=0) # no intentional extra claim
    ax.scatter([-0.5,0.5],[0.5,0.5],marker='x',color='#a13a31',s=55,label='Weyl-node positions')
    ax.set(xlabel=r'$k_z/\pi$',ylabel=r'$C(k_z)$',xlim=(-1,1),ylim=(-0.12,1.19),title='Exact 2D Chern slices and paired Weyl nodes')
    ax.legend(loc='upper right',fontsize=8);fig.tight_layout();save_plot(fig,out/'figures'/'chern_nodes.png')
    fig,ax=plt.subplots()
    for zval in [0,np.pi/4,0.45*np.pi]:
        xx=np.linspace(-np.pi,np.pi,1800)
        mask=(2-np.cos(xx)-np.cos(zval))<1
        ax.plot(xx[mask]/np.pi,-np.sin(xx[mask]),lw=2,label=rf'$k_z/\pi={zval/np.pi:.2f}$')
    ax.axhline(0,color='0.5',lw=0.6)
    ax.set(xlabel=r'$k_x/\pi$',ylabel=r'$E_{\mathrm{edge}}/t$',title='Analytic chiral edge branch and localization domain')
    ax.legend(fontsize=8);fig.tight_layout();save_plot(fig,out/'figures'/'edge_branches.png')
    fig,ax=plt.subplots()
    arc=np.linspace(-np.pi/2,np.pi/2,300)
    ax.plot(arc/np.pi,np.zeros_like(arc),color='#17659a',lw=3)
    ax.scatter([-0.5,0.5],[0,0],c=['#c23830','#c23830'],s=55,marker='x')
    ax.set(xlabel=r'$k_z/\pi$',ylabel=r'$k_x/\pi$',xlim=(-0.8,0.8),ylim=(-0.16,0.16),title='Zero-energy Fermi arc on the open-y surface')
    fig.tight_layout();save_plot(fig,out/'figures'/'fermi_arc.png')
    fig,axs=plt.subplots(1,2,figsize=(8.4,3.45),constrained_layout=True)
    g=np.linspace(-np.pi,np.pi,241)
    x,y=np.meshgrid(g,g,indexing='ij')
    f0=berry_xy(x,y,0)
    f1=berry_xy(x,y,0.70*np.pi)
    cap=max(abs(np.quantile(f0,0.995)),abs(np.quantile(f1,0.995)))
    for ax,f,zz in zip(axs,[f0,f1],[0,0.70*np.pi]):
        zf=ax.imshow(f.T,origin='lower',extent=[-1,1,-1,1],cmap='coolwarm',vmin=-cap,vmax=cap)
        ax.set(xlabel=r'$k_x/\pi$',ylabel=r'$k_y/\pi$',title=rf'$F_{{xy}},\ k_z/\pi={zz/np.pi:.2f}$')
    fig.colorbar(zf,ax=axs,shrink=.8,label='Berry curvature (lattice units)')
    save_plot(fig,out/'figures'/'berry_curvature.png')
    fig,ax=plt.subplots()
    arr=np.array(residuals)
    ax.loglog(arr[:,0],arr[:,2],'-o',label='Measured residual')
    ax.loglog(arr[:,0],arr[:,3],'--s',label='Certified upper bound')
    ax.set(xlabel=r'Cross-section width $N_y$ ($N_z=1.25N_y$)',ylabel=r'$\|(H-E)\psi\|/t$',title='Solid-torus cross-section: boundary quasimode convergence')
    ax.legend(fontsize=9);fig.tight_layout();save_plot(fig,out/'figures'/'toroidal_residual.png')
    fig,ax=plt.subplots()
    oo=np.array(optical)
    ax.plot(oo[:,0],oo[:,1],'-o',label=r'3D lattice Kubo, Gaussian $\eta/t=0.10$')
    ax.plot(oo[:,0],oo[:,2],'--',label='Two isotropic Weyl cones: slope 1/6')
    ax.set(xlabel=r'$\hbar\omega/t$',ylabel=r'$\mathrm{Re}\,\sigma_{xx}/(e^2/ha)$',title='Regularized interband optical conductivity')
    ax.legend(fontsize=8);fig.tight_layout();save_plot(fig,out/'figures'/'kubo_optical.png')
    with open(out/'data'/'verification_results.json','w') as f:
        json.dump(results,f,indent=2)
    print(json.dumps(results,indent=2))

if __name__=='__main__':main()
