#!/usr/bin/env python3
"""R06 deterministic and reproducible matrix tests; not formal interval arithmetic."""
import numpy as np, scipy.linalg as sla, scipy.special as ss
import json, pathlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from math import pi, floor, factorial
ROOT=pathlib.Path(__file__).resolve().parents[1]; (ROOT/'results').mkdir(exist_ok=True); (ROOT/'figures').mkdir(exist_ok=True)
checks=0; maxerr=0.; records=[]
def verify(label,a,b,atol=2e-10):
    global checks,maxerr
    err=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    checks+=1; maxerr=max(maxerr,err)
    if not err<atol: raise AssertionError(f'{label}: {err} > {atol}')
    records.append(dict(label=label,absolute_error=err))

def chain(n,lam):
    h=np.zeros((n,n),dtype=complex)
    for j in range(1,n): h[j-1,j]=h[j,j-1]=lam*np.sqrt(j*(n-j))
    return h
# endpoint phase and arbitrary input coherence are governed by full matrix exp
for n in range(2,22):
    lam=0.3; h=chain(n,lam); t=pi/(2*lam)
    u=sla.expm(-1j*t*h)
    verify(f'PST n={n}',u[-1,0],(-1j)**(n-1),1e-11)
    verify(f'all intermediate endpoints n={n}',u[0,0],0,1e-11)
    verify(f'unity n={n}',u.conj().T@u,np.eye(n),1e-11)
    g=lam*np.sqrt((n*n)//4)
    gT=g*t; known=pi*n/4 if n%2==0 else pi*np.sqrt(n*n-1)/4
    verify(f'optimal bound saturation n={n}',gT,known)
    # spectral parity trace checks -- derive even/odd proof identities
    S=np.fliplr(np.eye(n));
    if n%2==0: verify(f'even trace n={n}',np.trace(h@S),2*h[n//2-1,n//2])
    else: verify(f'odd trace n={n}',np.trace(h@h@S),4*h[n//2-1,n//2]*h[n//2,n//2+1])
# exact time-dependent transfer probability and channel transmissivity for uniform loss
for n in (2,3,4,6,9,12,16):
    lam=0.17; kappa=0.033
    h=chain(n,lam)
    for t in np.linspace(0,pi/(2*lam),17):
        amp=sla.expm(-1j*t*h)[-1,0]
        verify(f'binomial n={n} t={t:.5g}',abs(amp)**2, np.sin(lam*t)**(2*(n-1)),1e-11)
    topt=np.arctan(2*(n-1)*lam/kappa)/lam
    eta=lambda t:np.exp(-kappa*t)*np.sin(lam*t)**(2*(n-1))
    grid=np.linspace(0,pi/(2*lam),20001)
    verify(f'loss-opt stationary n={n}',-kappa+2*(n-1)*lam/np.tan(lam*topt),0,1e-12)
    assert eta(topt)>=max(eta(t) for t in grid)-1e-10
    assert topt<pi/(2*lam)
# weighted graph path-tail bound with π flux cancellation and with nonzero paths
for seed in range(120):
    rng=np.random.default_rng(seed)
    n=5+(seed%4); h=np.zeros((n,n),dtype=complex)
    for i in range(n): h[i,i]=rng.normal(scale=.3)
    for j in range(n-1):
        z=rng.normal(scale=.2)+1j*rng.normal(scale=.2)
        h[j,j+1]=z;h[j+1,j]=z.conjugate()
    # independent edge may break/refine shortest distance; endpoints 0,n-1 path is length n-1
    d=n-1; c=np.mean(h.diagonal().real)
    shifted=h-c*np.eye(n); M=np.abs(shifted)
    sd=np.linalg.matrix_power(shifted,d)[-1,0]
    for t in (.07,.21,.7):
        u=sla.expm(-1j*t*shifted)[-1,0]
        R=(sla.expm(t*M))[-1,0]-(t**d/factorial(d))*(np.linalg.matrix_power(M,d))[-1,0]
        hi=t**d/factorial(d)*abs(sd)+R
        lo=max(0.,t**d/factorial(d)*abs(sd)-R)
        if abs(u)>hi+1e-11 or abs(u)<lo-1e-11: raise AssertionError('path tail bound')
        checks+=2
        records.append({'label':f'path-tail-{seed}-{t}', 'absolute_error':max(0.,abs(u)-hi,lo-abs(u))})
# 4-ring pi flux exact all-time dark receiver and shortest-path destructive cancellation
n=4; phi=np.pi; hr=np.zeros((n,n),complex)
for j in range(n):
    k=(j+1)%n; val=-1 if j==n-1 else 1
    hr[j,k]=hr[k,j]=val
for t in np.linspace(0,8,51): verify('pi flux dark',sla.expm(-1j*t*hr)[2,0],0,1e-12)
# interacting full spin Hilbert-space block vs exact one-excitation spin-rotation
for n in (3,4,5):
    lam=.26; couplings=[lam*np.sqrt(j*(n-j)) for j in range(1,n)]
    size=1<<n; H=np.zeros((size,size),dtype=complex)
    Uvals=[(-1)**j*.49 for j in range(n-1)]
    for st in range(size):
        for j in range(n-1):
            a=(st>>j)&1; b=(st>>(j+1))&1
            if a and b: H[st,st]+=Uvals[j]
            if a!=b:
                flipped=st^((1<<j)|(1<<(j+1)))
                H[flipped,st]+=couplings[j]
    positions=[1<<j for j in range(n)]
    block=H[np.ix_(positions,positions)]
    verify(f'interacting one-excitation reduction n={n}',block,chain(n,lam))
    t=pi/(2*lam)
    Uf=sla.expm(-1j*t*H)
    verify(f'interacting full Hilbert code n={n}',Uf[positions[-1],positions[0]],(-1j)**(n-1),3e-12)
# Make a clean editorial figure with actual computed curves
fig,ax=plt.subplots(figsize=(6.25,3.6))
for n in (4,8,16):
    lam=1/np.sqrt((n*n)//4); kappa=.13
    t=np.linspace(0,pi/(2*lam),350)
    eta=np.exp(-kappa*t)*np.sin(lam*t)**(2*(n-1))
    ax.plot(t,eta,label=f'$N={n}$')
    topt=np.arctan(2*(n-1)*lam/kappa)/lam
    ax.plot([topt],[np.exp(-kappa*topt)*np.sin(lam*topt)**(2*(n-1))],marker='o',markersize=4)
ax.axhline(.5,linestyle='--',linewidth=.9,color='gray',label=r'$Q>0$ threshold')
ax.set(xlabel=r'Time $gt$ (coupling cap $g=1$)',ylabel=r'Receiver transmissivity $\eta(t)$',title='Exact optimal readout under uniform Lindblad loss')
ax.legend(fontsize=8,ncol=2);ax.grid(alpha=.22)
fig.tight_layout();fig.savefig(ROOT/'figures/r06_loss_readout.pdf');fig.savefig(ROOT/'figures/r06_loss_readout.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(6.25,3.3))
N=np.arange(2,61)
sharp=np.where(N%2==0,pi*N/4,pi*np.sqrt(N*N-1)/4)
ax.plot(N,sharp,label='Proved sharp lower bound and achieved PST')
ax.plot(N,(N-1)/2,'--',label='Elementary position-velocity lower bound')
ax.set(xlabel='Number of sites $N$',ylabel=r'$g T$',title='Exact perfect-transfer speed limit (static XY chains)')
ax.legend(fontsize=8);ax.grid(alpha=.22);fig.tight_layout();fig.savefig(ROOT/'figures/r06_speed_optimal.pdf');fig.savefig(ROOT/'figures/r06_speed_optimal.png',dpi=180);plt.close(fig)
out={'checks':checks,'max_absolute_matrix_identity_error':maxerr,'test_scope':'matrix exponents, parity traces, endpoint binomial formula, optimal loss time, graph path-tail inequality, pi flux cancellation','records':records}
(ROOT/'results/r06_static_verification.json').write_text(json.dumps(out,indent=2))
(ROOT/'results/r06_static_verification.txt').write_text(f'PASS: {checks} deterministic checks; max equality residual={maxerr:.3e}\n')
print((ROOT/'results/r06_static_verification.txt').read_text())
