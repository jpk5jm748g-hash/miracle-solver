#!/usr/bin/env python3
"""R5 finite-time entire-Fermi-sea stability under fully 3D iid Gaussian disorder.

Reference is the original physical Peierls tight-binding Hamiltonian, not a
continuum zero-mode. Theorem: endpoint spectral projectors via resolvent
integral + Duhamel unitary bound, without z-momentum conservation.
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,eigvalsh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
DATA=ROOT/'data';FIGS=ROOT/'figures'
DATA.mkdir(exist_ok=True);FIGS.mkdir(exist_ok=True)
SX=np.array([[0,1],[1,0]],complex);SY=np.array([[0,-1j],[1j,0]],complex)
SZ=np.diag([1.,-1.]).astype(complex)
TX=(SZ-1j*SX)/2;TY=(SZ-1j*SY)/2;TZ=SZ/2

def lattice(mx,ly,lz,phase_z,theta_x,theta_y,theta_z,potential=None):
    lx=4*mx;n=lx*ly*lz;dim=2*n
    if potential is None:potential=np.zeros(n)
    assert len(potential)==n
    H=np.zeros((dim,dim),complex)
    def idx(x,y,z):return (x*ly+y)*lz+z
    for x in range(lx):
      for y in range(ly):
       for z in range(lz):
        i=2*idx(x,y,z)
        H[i:i+2,i:i+2]+=-2*SZ+potential[idx(x,y,z)]*np.eye(2)
        hops=[((x+1)%lx,y,z,TX,np.exp(1j*theta_x) if x==lx-1 else 1),
              (x,(y+1)%ly,z,TY,np.exp(1j*(x*np.pi/2+(theta_y if y==ly-1 else 0)))),
              (x,y,(z+1)%lz,TZ,np.exp(1j*(phase_z+(theta_z if z==lz-1 else 0))))]
        for xx,yy,zz,T,w in hops:
            j=2*idx(xx,yy,zz);B=T*w
            H[i:i+2,j:j+2]+=B
            H[j:j+2,i:i+2]+=B.conj().T
    assert np.max(np.abs(H-H.conj().T))<1e-12
    return H

def full_slater_electrons(mx,ly,lz,theta_x,theta_y,theta_z,potential,T,steps):
    shift=2*np.pi/lz
    h0=lattice(mx,ly,lz,0,theta_x,theta_y,theta_z,potential)
    hf=lattice(mx,ly,lz,shift,theta_x,theta_y,theta_z,potential)
    w0,v0=eigh(h0,check_finite=False)
    wf,vf=eigh(hf,check_finite=False)
    Y=v0[:,w0<0].copy();P=Y.shape[1];pf=vf[:,wf<0]
    dt=T/steps
    for i in range(steps):
        phi=(i+.5)*shift/steps
        h=lattice(mx,ly,lz,phi,theta_x,theta_y,theta_z,potential)
        w,vec=eigh(h,check_finite=False)
        Y=vec@(np.exp(-1j*w*dt)[:,None]*(vec.conj().T@Y))
    overlap=float(np.sum(abs(pf.conj().T@Y)**2))
    particles=float(P-overlap); holes=float(pf.shape[1]-overlap)
    return {'particles':particles,'holes':holes,'rank_initial':P,'rank_final':int(pf.shape[1]),
            'gram_error':float(np.max(abs(Y.conj().T@Y-np.eye(P)))),
            'clean_gap_initial':float(np.min(abs(w0))),'clean_gap_final':float(np.min(abs(wf))),
            'steps':steps,'T':T}

def main():
    mx,ly,lz=1,2,6; thx=0.37;thy=np.pi;thz=2*np.pi*.173
    N=4*mx*ly*lz; dim=2*N
    seed=20261116
    sigma=3.e-7; delta=.001
    rng=np.random.default_rng(seed)
    pot=rng.normal(0,sigma,N)
    realized_v=float(np.max(abs(pot)))
    v_prob=sigma*math.sqrt(2*math.log(2*N/delta))
    H0=lattice(mx,ly,lz,0,thx,thy,thz,np.zeros(N))
    HF=lattice(mx,ly,lz,2*np.pi/lz,thx,thy,thz,np.zeros(N))
    g=float(min(np.min(abs(eigvalsh(H0))),np.min(abs(eigvalsh(HF)))))
    assert v_prob<g,(v_prob,g)
    result={'geometry':{'lx':4*mx,'ly':ly,'lz':lz,'dim':dim,'theta_x':thx,'theta_y':thy,'theta_z':thz},
            'gaussian':{'seed':seed,'sigma':sigma,'delta':delta,'realized_norm':realized_v,
                        'probability_norm_bound':v_prob},'endpoint_clean_gap':g,'runs':[]}
    print('R5 3D drive: dim=',dim,'clean gap=',g,'v_prob=',v_prob,flush=True)
    for T in [8.,20.,36.]:
        # Two separate time-step grids verify midpoint convergence.
        base=max(100,int(6*T))
        clean=full_slater_electrons(mx,ly,lz,thx,thy,thz,np.zeros(N),T,base)
        noisy=full_slater_electrons(mx,ly,lz,thx,thy,thz,pot,T,base)
        assert clean['rank_initial']==clean['rank_final']
        assert noisy['rank_initial']==clean['rank_initial']
        assert noisy['rank_final']==clean['rank_final']
        rank=clean['rank_initial']
        bound_actual=(dim+rank)*realized_v/(2*(g-realized_v))+2*rank*realized_v*T
        bound_prob=(dim+rank)*v_prob/(2*(g-v_prob))+2*rank*v_prob*T
        diff=abs(noisy['particles']-clean['particles'])
        assert diff<=bound_actual+2e-8, (diff,bound_actual)
        assert abs((noisy['holes']-clean['holes'])-(noisy['particles']-clean['particles']))<3e-9
        assert noisy['gram_error']<2e-11 and clean['gram_error']<2e-11
        result['runs'].append({'T':T,'steps':base,'initial_rank':rank,
                              'clean_electrons':clean['particles'],'Gaussian_electrons':noisy['particles'],
                              'clean_holes':clean['holes'],'Gaussian_holes':noisy['holes'],
                              'abs_difference':diff,'bound_realized_norm':bound_actual,
                              'bound_at_probability_norm':bound_prob,
                              'unitary_gram_error':max(clean['gram_error'],noisy['gram_error'])})
        print('T=',T,'clean=',clean['particles'],'Gaussian=',noisy['particles'],
              'diff=',diff,'cert=',bound_actual,flush=True)
    T=20.;base=120
    s1=full_slater_electrons(mx,ly,lz,thx,thy,thz,pot,T,base)
    s2=full_slater_electrons(mx,ly,lz,thx,thy,thz,pot,T,base*2)
    result['time_discretization']={'T':T,'steps_coarse':base,'steps_fine':base*2,
         'electrons_coarse':s1['particles'],'electrons_fine':s2['particles'],
         'abs_difference':abs(s1['particles']-s2['particles'])}
    with (DATA/'r5_full3d_drive_stability.json').open('w') as f:json.dump(result,f,indent=2)
    fig,ax=plt.subplots(figsize=(6.1,3.7))
    r=result['runs'];x=[q['T'] for q in r]
    ax.semilogy(x,[q['abs_difference'] for q in r],'o-',label='Actual full-Slater Gaussian deviation')
    ax.semilogy(x,[q['bound_realized_norm'] for q in r],'s--',label='Proved deterministic norm bound')
    ax.semilogy(x,[q['bound_at_probability_norm'] for q in r],':',label='99.9%-event bound')
    ax.set(xlabel=r'Time $T$ ($\hbar/t$)',ylabel='Electron-count deviation',
           title='Full 3D iid Gaussian lattice: finite-time flux-drive continuity')
    ax.grid(alpha=.2,which='both');ax.legend(fontsize=7.5)
    fig.tight_layout();fig.savefig(FIGS/'r5_full_3d_fermion_drive_bound.png',dpi=180);plt.close(fig)
    print('R5 3D drive PASS; numerical step refinement=',result['time_discretization'],flush=True)

if __name__=='__main__':main()
