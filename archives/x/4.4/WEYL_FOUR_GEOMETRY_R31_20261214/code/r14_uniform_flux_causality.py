#!/usr/bin/env python3
"""R14 independent finite-matrix checks; theoretical bounds are proved in paper.tex.
Units: hopping energy t=1, a=hbar=1; on-site sigma_z plus iid scalar Gaussians.
"""
import json, csv, math
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import norm
from scipy.special import gammainc
from scipy.optimize import minimize_scalar
from scipy.special import gammaln

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'; DATA.mkdir(exist_ok=True)
rng=np.random.default_rng(14112026)
I=1j
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex)
sz=np.diag([1.,-1.]).astype(complex)
Tx=(sz-1j*sx)/2; Ty=(sz-1j*sy)/2; Tz=sz/2
Tmap={0:Tx,1:Ty,2:Tz}
assert abs(norm(Tx,2)-1)<1e-14 and abs(norm(Ty,2)-1)<1e-14 and abs(norm(Tz,2)-0.5)<1e-14

# stable upper Poisson-series tail: sum_{n>=d} alpha**n/n! = exp(alpha)*gammainc(d,alpha).
def tail(d,alpha):
    if d<=0: return math.exp(alpha)
    return math.exp(alpha)*float(gammainc(d,alpha))

def ball(R):
    return sorted([(x,y,z) for x in range(-R,R+1) for y in range(-R,R+1) for z in range(-R,R+1) if abs(x)+abs(y)+abs(z)<=R])

def build(sites,potential,flux):
    index={p:i for i,p in enumerate(sites)}; n=len(sites)
    A=sparse.lil_matrix((2*n,2*n),dtype=complex)
    for p,i in index.items():
        A[2*i:2*i+2,2*i:2*i+2]=(-2*sz+potential[p]*np.eye(2))
        for j in range(3):
            p2=tuple(p[k]+int(k==j) for k in range(3))
            if p2 not in index: continue
            k=index[p2]
            phase=np.exp(1j*flux*p[0]) if j==1 else 1
            # H_{p,p2}=T_j exp(i Peierls phase); hermitian reverse
            A[2*i:2*i+2,2*k:2*k+2]=Tmap[j]*phase
            A[2*k:2*k+2,2*i:2*i+2]=Tmap[j].conj().T*np.conj(phase)
    return A.tocsr()

def outside_edges(S):
    Sset=set(S); edges=[]
    for p in S:
        for j in range(3):
            for sign in (-1,1):
                p2=tuple(p[k]+(sign if k==j else 0) for k in range(3))
                if p2 not in Sset:
                    edges.append((p,p2, 1. if j<2 else 0.5))
    return edges

def contraction(s,sigma):
    g=np.exp(-s*np.log(2)/2+gammaln((1-s)/2)-np.log(np.pi)/2)
    return 2*g*(4+2**(1-s))*sigma**(-s)

opt=minimize_scalar(lambda s: (2*np.exp(-s*np.log(2)/2+gammaln((1-s)/2)-np.log(np.pi)/2)*(4+2**(1-s)))**(1/s),bounds=(.1,.95),method='bounded', options={'xatol':1e-13})
threshold=opt.fun
assert abs(threshold-106.557145277317)<2e-8

all_cases=[]
for R in (2,3):
    inside=ball(R); outer=ball(R+1)
    S={p:i for i,p in enumerate(inside)}
    boundary_sum=sum(w for p,v,w in outside_edges(inside))
    assert len(set(inside))==len(inside)
    for flux,sigma,T in [(0.,0.,0.14),(np.pi/2,2.,0.14),(0.7,25.,0.14),(np.pi/2,80.,0.07)]:
        potential={p:float(sigma*rng.normal()) for p in outer}
        Hbig=build(outer,potential,flux); Hsmall=build(inside,potential,flux)
        u=(0,0,0)
        v0=np.zeros(2*len(outer),dtype=complex); v0[2*outer.index(u)]=1.
        w0=np.zeros(2*len(inside),dtype=complex); w0[2*inside.index(u)]=1.
        psi_big=expm_multiply(-1j*T*Hbig,v0,traceA=-1j*T*Hbig.diagonal().sum())
        psi_small=expm_multiply(-1j*T*Hsmall,w0,traceA=-1j*T*Hsmall.diagonal().sum())
        small_embed=np.zeros_like(psi_big)
        for p,j in S.items():
            i=outer.index(p); small_embed[2*i:2*i+2]=psi_small[2*j:2*j+2]
        actual=float(np.linalg.norm(psi_big-small_embed))
        alpha=5*T
        bound=(boundary_sum/5)*tail(R+1,alpha)
        assert actual < bound+1e-12, (actual,bound)
        zsecond=float(sum((p[2]**2)*np.sum(abs(psi_big[2*i:2*i+2])**2) for i,p in enumerate(outer)))
        assert zsecond <= T*T+3e-10,(zsecond,T*T)
        # Independent single-site amplitude check for all v and the exact Poisson tails.
        max_ratio=0.
        for i,p in enumerate(outer):
            d=sum(abs(x) for x in p)
            amp=float(np.linalg.norm(psi_big[2*i:2*i+2]))
            b=tail(d,alpha)
            assert amp <= b + 2e-11, (p,amp,b)
            max_ratio=max(max_ratio,amp/b)
        all_cases.append({'R':R,'outer_sites':len(outer),'flux':float(flux),'sigma':sigma,'T':T,'boundary_sum':boundary_sum,'actual_boundary_error':actual,'certified_boundary_error':bound,'observed_z_second_moment':zsecond,'rms_bound_squared':T*T,'max_site_amplitude_over_certified_tail':max_ratio,'pass':True})

# Independent resolvent-Schur check for several magnetic phases, without using FMM assumptions.
schur_cases=[]
for flux,sigma in [(0.,0.),(math.pi/5,2.),(math.pi/2,25.),(math.sqrt(2),80.)]:
    sites=ball(1); potential={p:float(sigma*rng.normal()) for p in sites}
    H=build(sites,potential,flux).toarray(); n=len(sites)
    z=.17+.19j
    G=np.linalg.inv(H-z*np.eye(2*n))
    u=sites.index((0,0,0)); v=sites.index((1,0,0))
    kept=np.array([k for k in range(2*n) if k//2 !=u]); Gdel=np.linalg.inv(H[np.ix_(kept,kept)]-z*np.eye(len(kept)))
    pos={old:j for j,old in enumerate(kept)}
    rhs=np.zeros((2,2),complex)
    for w,p in enumerate(sites):
        if sum(abs(x) for x in p)==1:
            HW=H[2*u:2*u+2,2*w:2*w+2]
            rhs += HW @ Gdel[np.ix_([pos[2*w],pos[2*w+1]],[pos[2*v],pos[2*v+1]])]
    rhs=-G[2*u:2*u+2,2*u:2*u+2]@rhs
    lhs=G[2*u:2*u+2,2*v:2*v+2]
    err=float(np.linalg.norm(lhs-rhs))
    assert err < 1e-11, err
    schur_cases.append({'flux':float(flux),'sigma':sigma,'schur_identity_error':err,'pass':True})

out={'description':'R14 universal finite-time hopping causality / truncation certificates; all tests on exact two-orbital Weyl lattice','seed':14112026,'hopping_norms':{'x':1,'y':1,'z':.5},'max_hopping_row_sum':5,'optimized_R13_sigma_threshold':threshold,'optimal_s':opt.x,'cases':all_cases,'schur_cases':schur_cases,'all_pass':True}
(DATA/'r14_verification.json').write_text(json.dumps(out,indent=2,allow_nan=False))
with open(DATA/'r14_boundary_certificates.csv','w',newline='') as fh:
    wr=csv.DictWriter(fh,fieldnames=all_cases[0].keys()); wr.writeheader(); wr.writerows(all_cases)
print('R14 PASS',len(all_cases),'propagation cases;',len(schur_cases),'Schur cases; sigma_*',threshold)
for c in all_cases: print('R',c['R'],'flux',round(c['flux'],3),'sigma',c['sigma'],'T',c['T'],'actual',f"{c['actual_boundary_error']:.8g}",'bound',f"{c['certified_boundary_error']:.8g}",'z2',f"{c['observed_z_second_moment']:.8g}")

# Plot: boundary error alongside its certificate; the certificate is a proved (not fitted) bound.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(7.0,3.35))
x=np.arange(len(all_cases))
ax.semilogy(x+0.13,[c['certified_boundary_error'] for c in all_cases], 'o-',label='proved upper bound')
ax.semilogy(x-0.13,[c['actual_boundary_error'] for c in all_cases], 's-',label='actual finite-matrix error')
ax.set_xticks(x,[f"R={c['R']}\nB={c['flux']:.2g}, σ={c['sigma']:g}" for c in all_cases],fontsize=7)
ax.set_ylabel('State-vector norm error'); ax.set_title('R14: disorder- and flux-uniform finite-domain propagation certificate')
ax.grid(True,axis='y',alpha=.25); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(ROOT/'figures'/'r14_universal_boundary_certificate.png',dpi=180); plt.close(fig)
