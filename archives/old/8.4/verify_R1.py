#!/usr/bin/env python3
"""Deterministic reference-model checks; not a full-vector Maxwell solver."""
import json, math, itertools, pathlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.linalg import expm
P=pathlib.Path(__file__).resolve().parent
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1.,-1.]).astype(complex)
def h(k,l,m): return np.sin(k)*sx+np.sin(l)*sy+(m+np.cos(k)+np.cos(l))*sz

def chern(m,N):
    u=np.empty((N,N,2),complex)
    for i,j in itertools.product(range(N),repeat=2):
        u[i,j]=np.linalg.eigh(h(2*np.pi*i/N,2*np.pi*j/N,m))[1][:,0]
    x=np.sum(u.conj()*np.roll(u,-1,axis=0),axis=2); y=np.sum(u.conj()*np.roll(u,-1,axis=1),axis=2)
    mn=min(np.min(abs(x)),np.min(abs(y))); x/=abs(x); y/=abs(y)
    f=np.angle(x*np.roll(y,-1,axis=0)*np.roll(x,-1,axis=1).conj()*y.conj())
    return float(f.sum()/2/np.pi),float(mn),float(abs(f).max())

def strip(k,m,W):
    B=(sz-1j*sy)/2
    H=np.kron(np.eye(W), np.sin(k)*sx+(m+np.cos(k))*sz)
    H+=np.kron(np.diag(np.ones(W-1),1),B)+np.kron(np.diag(np.ones(W-1),-1),B.conj().T)
    return H

def edge_check(k,m,W):
    q=-(m+np.cos(k)); a=np.kron(q**np.arange(W),np.array([1,-1])/np.sqrt(2)); a/=np.linalg.norm(a)
    H=strip(k,m,W); E=-np.sin(k); r=np.linalg.norm(H@a-E*a); bound=abs(q)**W/np.sqrt(np.sum(q**(2*np.arange(W))))
    dist=np.min(abs(np.linalg.eigvalsh(H)-E)); assert r<=bound+1e-12 and dist<=r+1e-12
    return dict(W=W,k=k,lambda_=q,residual=float(r),analytic_residual=float(bound),spectral_distance=float(dist))

def sym_basis(d,n):
    occ=list(itertools.combinations_with_replacement(range(d),n)); S=np.zeros((d**n,len(occ)),complex)
    for j,a in enumerate(occ):
        p=set(itertools.permutations(a))
        for b in p: S[np.ravel_multi_index(b,(d,)*n),j]=1/np.sqrt(len(p))
    return S

def kron_n(T,n):
    a=np.array([[1]],complex)
    for _ in range(n): a=np.kron(a,T)
    return a

def channel_checks():
    rng=np.random.default_rng(12345); errors=[]; fid_errors=[]; wedge=[]
    for n in range(1,5):
        eta=.91; theta=.12; S=sym_basis(2,n); T=np.sqrt(eta)*np.diag(np.exp(1j*np.array([-theta,theta])))
        A=S.conj().T@kron_n(T,n)@S; psi=np.zeros(n+1,complex); psi[[0,-1]]=1/np.sqrt(2)
        f=abs(np.vdot(psi,A@psi))**2; target=eta**n*np.cos(n*theta)**2
        assert abs(f-target)<1e-12; wedge.append(dict(n=n,fidelity=float(f),exact=float(target)))
        for _ in range(20):
            z=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)); G=(z+z.conj().T)/2; G*=.08/np.linalg.norm(G,2)
            T=expm(1j*G)@np.diag([.94,.99]); A=S.conj().T@kron_n(T,n)@S
            sv=np.linalg.svd(T,compute_uv=False)[-1]; sn=np.linalg.svd(A,compute_uv=False)[-1]
            errors.append(abs(sn-sv**n)); delta=np.linalg.norm(A-np.eye(n+1),2)
            assert delta<=n*np.linalg.norm(T-np.eye(2),2)+1e-12
            psi=rng.normal(size=n+1)+1j*rng.normal(size=n+1); psi/=np.linalg.norm(psi)
            F=abs(np.vdot(psi,A@psi))**2; low=max(0,1-delta)**2
            fid_errors.append(max(0,low-F)); assert F+1e-12>=low
    assert max(errors)<1e-12
    return dict(max_singular_power_error=float(max(errors)),max_fidelity_bound_violation=float(max(fid_errors)),wedge=wedge)

def qec():
    C=np.zeros((3,3,3,3),complex)
    for s,j in itertools.product(range(3),repeat=2): C[j,(j+s)%3,(j+2*s)%3,s]=1/np.sqrt(3)
    err=0
    for a,s,t in itertools.product(range(3),repeat=3):
        A=np.moveaxis(C[:,:,:,s],a,0).reshape(3,9); B=np.moveaxis(C[:,:,:,t],a,0).reshape(3,9)
        err=max(err,np.max(abs(A@B.conj().T-(np.eye(3)/3 if s==t else 0))))
    assert err<1e-12
    return float(err)

def main():
    out={"scope":"finite-dimensional reference models; floating point; not a Maxwell or fabrication certificate", "chern":[],"edge":[],"channel":channel_checks(),"qec_max_KL_residual":qec()}
    for m in [-3,-1,1,3]:
        exact={-3:0,-1:-1,1:1,3:0}[m]
        for N in [11,31,61]:
            c,mn,f=chern(m,N); assert abs(c-exact)<1e-10
            out['chern'].append(dict(m=m,N=N,chern=c,analytic=exact,min_link=mn,max_plaquette_phase=f))
    for W in [4,8,16,32]: out['edge'].append(edge_check(.8,-1,W))
    ks=np.linspace(-np.pi,np.pi,151); vals=np.array([np.linalg.eigvalsh(strip(k,-1,20)) for k in ks]);
    fig,ax=plt.subplots(figsize=(6.5,3.2)); ax.plot(ks,vals,color='#8295a9',lw=.65); mask=abs(-1+np.cos(ks))<1; ax.plot(ks[mask],-np.sin(ks[mask]),'--',color='#b04a33',lw=1.7,label='Left half-space edge'); ax.set(xlabel=r'$k_x$ (rad)',ylabel='Normalized eigenvalue',title='QWZ strip: 20 transverse cells, m = -1'); ax.legend(loc='upper right',fontsize=8); fig.tight_layout(); fig.savefig(P/'strip.pdf'); plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.5,3.2)); ns=np.arange(1,11); eta=.99
    for theta in [0,.02,.1,.2]: ax.plot(ns,eta**ns*np.cos(np.minimum(ns*theta,np.pi/2))**2,marker='o',ms=3,label=f'phase radius = {theta:g} rad')
    ax.set(xlabel='Photon number n',ylabel='Worst-case squared fidelity',ylim=(0,1.03)); ax.legend(fontsize=8); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(P/'frontier.pdf'); plt.close(fig)
    (P/'verification_R1.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
if __name__=='__main__': main()
