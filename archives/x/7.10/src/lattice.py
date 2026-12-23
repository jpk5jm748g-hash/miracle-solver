#!/usr/bin/env python3
"""Twisted toroidal scalar polarized phonon network; no proprietary dependencies.
SI interpretation: stiffness N/m; mass kg. Frequencies angular rad/s.
"""
from dataclasses import dataclass
from typing import Optional
import numpy as np
from scipy.sparse import coo_matrix
from scipy.linalg import expm
from scipy.sparse.linalg import eigsh

@dataclass(frozen=True)
class Parameters:
    N: int=12
    M: int=8
    R: int=4
    m: float=1.0
    K: float=7.0
    Kc: float=20.0
    t1: float=0.6
    t2: float=3.0
    tc: float=0.04
    kth: float=0.04
    klong: float=0.30
    kp: float=0.05
    def __post_init__(self):
        assert self.N>=3 and self.M>=3 and self.R>=1
        assert self.t2>self.t1>0 and self.m>0
        assert self.K > self.t1+self.t2+self.tc
        assert self.Kc > self.M*self.tc
    @property
    def S(self): return (2*self.R+1)*self.M+1
    @property
    def dim(self): return self.N*2*self.S
    @property
    def bandwidth(self): return 4*self.kth+4*self.klong+2*self.kp
    @property
    def radial_gap(self): return self.t2-self.t1
    @property
    def center_norm(self): return self.tc*np.sqrt(self.M)
    @property
    def global_gap_lower(self): return self.radial_gap-self.bandwidth-2*self.center_norm
    @property
    def rho(self): return self.t1/self.t2

def site(p:Parameters,j:int,l:int,r:int,a:int=0):
    return (j*2+l)*p.S + (r*p.M+a if r<=2*p.R else (2*p.R+1)*p.M)


def build(p:Parameters, twisted=True, noises:Optional[np.ndarray]=None, smooth_tau:float=0.7, sigma:float=0.0, seed:int=19):
    """Return real symmetric stiffness, item list and optional Gaussian perturbation.
    Every item is (i,k,w,j,class), with k=None for pinning.
    Noise is Gaussian heat-kernel smoothing over j with independent class coordinates.
    noised weights = w + sigma * exp(-tau*L_N/2) @ standard_normal.
    """
    items=[]
    ci=0
    for j in range(p.N):
        cls=0
        def add(i,k,w):
            nonlocal cls
            items.append((i,k,w,j,cls)); cls+=1
        # radial spring chain, with core-to-central-star spring
        for l in range(2):
            for a in range(p.M):
                for r in range(2*p.R):
                    add(site(p,j,l,r,a),site(p,j,l,r+1,a),p.t1 if r%2==0 else p.t2)
                add(site(p,j,l,2*p.R,a),site(p,j,l,2*p.R+1),p.tc)
        # theta springs
        for l in range(2):
            for r in range(2*p.R+1):
                for a in range(p.M):
                    add(site(p,j,l,r,a),site(p,j,l,r,(a+1)%p.M),p.kth)
        # longitudinal, with channel swap precisely at seam
        for l in range(2):
            l_next=(1-l) if twisted and j==p.N-1 else l
            for r in range(2*p.R+2):
                for a in range(p.M if r<=2*p.R else 1):
                    add(site(p,j,l,r,a),site(p,(j+1)%p.N,l_next,r,a),p.klong)
        # interlayer springs
        for r in range(2*p.R+2):
            for a in range(p.M if r<=2*p.R else 1):
                add(site(p,j,0,r,a),site(p,j,1,r,a),p.kp)
        # positive foundation springs calibrated to have uniform ring diagonal K
        for l in range(2):
            for r in range(2*p.R+1):
                tminus= (p.t2 if (r-1)%2==1 else p.t1) if r>=1 else 0.
                tplus= (p.t1 if r%2==0 else p.t2) if r<2*p.R else 0.
                pin=p.K - tminus - tplus - (p.tc if r==2*p.R else 0.)
                assert pin>=0, (r,pin)
                for a in range(p.M): add(site(p,j,l,r,a),None,pin)
            add(site(p,j,l,2*p.R+1),None,p.Kc-p.M*p.tc)
        if j==0: nclass=cls
        else: assert nclass==cls
    assert len(items)==p.N*nclass
    noise=np.zeros((p.N,nclass))
    if sigma:
        if noises is None:
            L=2*np.eye(p.N)
            for j in range(p.N):
                L[j,(j+1)%p.N]-=1
                L[j,(j-1)%p.N]-=1
            noise=sigma*(expm(-0.5*smooth_tau*L) @ np.random.default_rng(seed).standard_normal((p.N,nclass)))
        else:
            assert noises.shape==(p.N,nclass)
            noise=noises
    rows=[];cols=[];vals=[];maxdegree=np.zeros(p.dim,dtype=int)
    drows=[];dcols=[];dvals=[]
    for i,k,w,j,c in items:
        e=noise[j,c]
        def addmat(rr,cc,v): rows.append(rr); cols.append(cc); vals.append(v)
        def adddelta(rr,cc,v): drows.append(rr);dcols.append(cc);dvals.append(v)
        if k is None:
            addmat(i,i,w+e)
            if e: adddelta(i,i,e)
        else:
            maxdegree[i]+=1;maxdegree[k]+=1
            for rr,cc,fac in ((i,i,1),(k,k,1),(i,k,-1),(k,i,-1)):
                addmat(rr,cc,fac*(w+e))
                if e: adddelta(rr,cc,fac*e)
    K=coo_matrix((vals,(rows,cols)),shape=(p.dim,p.dim)).tocsr()
    V=coo_matrix((dvals,(drows,dcols)),shape=(p.dim,p.dim)).tocsr()
    return K,V,{'N_edges_and_pins':len(items),'nclass':nclass,'dmax':int(maxdegree.max()), 'max_abs_noise':float(np.max(abs(noise)))}


def exact_edge_mode(p:Parameters,p_angular=1,sigma=-1,n=0,twisted=True):
    assert 0<p_angular<p.M and sigma in [-1,1]
    q=(2*n+(1 if (twisted and sigma==-1) else 0))*np.pi/p.N
    z=np.array([(-p.rho)**h for h in range(p.R+1)],float)
    z/=np.linalg.norm(z)
    psi=np.zeros(p.dim,dtype=complex)
    for j in range(p.N):
        axial=np.exp(1j*q*j)/np.sqrt(p.N)
        for l in range(2):
            layer=(1 if l==0 else sigma)/np.sqrt(2)
            for a in range(p.M):
                azimuth=np.exp(2j*np.pi*p_angular*a/p.M)/np.sqrt(p.M)
                for h in range(p.R+1):
                    psi[site(p,j,l,2*h,a)]=axial*layer*azimuth*z[h]
    lam=p.K+4*p.kth*np.sin(np.pi*p_angular/p.M)**2+4*p.klong*np.sin(q/2)**2+(1-sigma)*p.kp
    return psi,lam,q


def analytical_radial_bulk(p:Parameters):
    vals=[np.sqrt(p.t1**2+p.t2**2+2*p.t1*p.t2*np.cos(k*np.pi/(p.R+1))) for k in range(1,p.R+1)]
    return np.array(sorted(vals))


def gaussian_certification(p:Parameters,epsilon=0.01,sigma=0.0003,tau=0.7,seed=19):
    K0,V0,info0=build(p,twisted=True)
    K,V,info=build(p,twisted=True,sigma=sigma,smooth_tau=tau,seed=seed)
    E=info['N_edges_and_pins']
    a=sigma*np.sqrt(2*np.log(2*E/epsilon))
    delta=(2*info['dmax']+1)*a
    # This delta applies if |all errors|<=a. Calculated sample should pass event.
    observed_bound=(2*info['dmax']+1)*info['max_abs_noise']
    psi,lam,q=exact_edge_mode(p)
    sample_shift=float(np.linalg.norm(V @ psi))
    return {
        'sigma_per_spring_N_per_m':sigma,'heat_tau':tau,'epsilon':epsilon,
        'spring_count':E,'max_graph_degree':info['dmax'],
        'max_abs_observed_error_N_per_m':info['max_abs_noise'],
        'simulated_event_below_threshold':bool(info['max_abs_noise']<=a),
        'high_probability_max_error_limit_N_per_m':a,
        'high_probability_operator_error_bound_N_per_m':delta,
        'observed_sample_operator_bound_N_per_m':observed_bound,
        'observed_sample_action_on_exact_mode_N_per_m':sample_shift,
        'global_gap_if_Gaussian_event_N_per_m': p.global_gap_lower-2*delta,
        'sample_twisted_stiffness_min_estimate':float(eigsh(K,k=1,which='SA',return_eigenvectors=False)[0]),
    }
