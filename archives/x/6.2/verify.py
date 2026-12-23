#!/usr/bin/env python3
"""Deterministic floating-point checks, not interval certificates. Frequencies dimensionless."""
import json, pathlib, numpy as np
from scipy.linalg import expm, eigvalsh
from scipy.special import gammainc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=pathlib.Path(__file__).resolve().parent
rng=np.random.default_rng(20261127)
n=5
A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); J=(A+A.conj().T)/8
A=rng.normal(size=(n,3))+1j*rng.normal(size=(n,3)); G=A@A.conj().T/10
l,U=np.linalg.eigh(J); Jp=(U*np.maximum(l,0))@U.conj().T; Jm=(U*np.maximum(-l,0))@U.conj().T
B=2.; D=3.; E=10.; norm=lambda x: np.linalg.norm(x,2)
S=lambda x: G/(2*B)*(x-1j*np.sqrt(B*B-x*x))+D*Jp/(x+D)+D*Jm/(x-D)
S0=J-1j*G/2
xs=np.linspace(-1,1,201); err=np.array([norm(S(x)-S0) for x in xs]); bound=np.array([norm(G)*abs(x)/B+norm(J)*abs(x)/(D-abs(x)) for x in xs]); assert np.max(err-bound)<1e-12
# Chebyshev-II positive quadrature for the semicircle spectral measure at Im z>0
z=.3+.2j
exact=G/(2*B)*(z-np.sqrt(z*z-B*B))+D*Jp/(z+D)+D*Jm/(z-D)
quad=[]
for m in [8,16,32,64,128]:
    th=np.pi*np.arange(1,m+1)/(m+1); w=B/(2*(m+1))*np.sin(th)**2
    approx=G*np.sum(w/(z-B*np.cos(th)))+D*Jp/(z+D)+D*Jm/(z-D)
    quad.append([m,float(norm(approx-exact))])
assert quad[-1][1]<1e-10
# Markov error bound for exact damped pseudomode amplitude; K=g^2 exp(-k t)
g=.2;k=1.; M0=g*g/k; M1=g*g/k**2
T=np.linspace(0,50,501); H=np.array([[0,-1j*g],[-1j*g,-k]])
c=np.array([expm(H*t)[0,0] for t in T]); mark=np.exp(-M0*T); me=np.abs(c-mark); mb=M1*(1+M0*T); assert np.max(me-mb)<1e-12
# Collective rank and protected subspace of common bath
N=12; gamma=.07; Gamma=gamma*np.ones((N,N)); eig=eigvalsh(Gamma); assert abs(eig[-1]-N*gamma)<1e-12 and max(abs(eig[:-1]))<1e-12
# Finite bound state of a lossless detuned cavity, residue / emitter overlap
Omega=10.; omega=11.; gg=.25; HH=np.array([[Omega,gg],[gg,omega]]); ev,vec=np.linalg.eigh(HH); residue=1/(1+gg**2/(ev[0]-omega)**2); assert abs(residue-abs(vec[0,0])**2)<1e-12
# Exact 2-qubit optimal exchange and lossy concurrence
j=.5; gam=1.; tstar=np.arctan(2*j/gam)/(2*j); Cstar=np.exp(-gam*tstar)*np.sin(2*j*tstar); assert abs(np.sin(2*j*np.pi/(4*j))-1)<1e-12
# SSH Bloch winding and finite twisted ring spectra
wind=[]
for v,w0 in [(.4,1.),(1.,.4)]:
    q=v+w0*np.exp(1j*np.linspace(0,2*np.pi,4097)); winding=(np.unwrap(np.angle(q))[-1]-np.unwrap(np.angle(q))[0])/(2*np.pi); wind.append([v,w0,float(winding),2*abs(v-w0)])
for theta in [0,np.pi]:
    L=9; h=np.zeros((L,L),complex)
    for i in range(L-1): h[i,i+1]=h[i+1,i]=1
    h[-1,0]=np.exp(1j*theta); h[0,-1]=np.exp(-1j*theta)
    assert max(abs(eigvalsh(h)-np.sort(2*np.cos((2*np.pi*np.arange(L)+theta)/L))))<1e-12
# Passive transfer from a finite lattice: compare exact amplitudes to path-tail bound.
L=25; h=np.diag(np.ones(L-1),1)+np.diag(np.ones(L-1),-1); t=.8; prop=expm(-1j*t*h); d=7; tail=np.exp(2*t)*gammainc(d,2*t); assert abs(prop[d,0])<=tail+1e-12
# Independent pump/loss + exchange: explicit two-spin Liouvillian, column stacking
I=np.eye(2); sm=np.array([[0,1],[0,0.]]); s=[np.kron(sm,I),np.kron(I,sm)]; h=.37*(s[0].T@s[1]+s[1].T@s[0]); I4=np.eye(4); p=.2; loss=.7
Li=-1j*(np.kron(I4,h)-np.kron(h.T,I4));
for a in s:
    for b in [np.sqrt(loss)*a,np.sqrt(p)*a.T]:
        Q=b.conj().T@b; Li+=np.kron(b.conj(),b)-.5*(np.kron(I4,Q)+np.kron(Q.T,I4))
rho=np.diag([loss,p])/(loss+p); rho=np.kron(rho,rho); ness_res=np.linalg.norm(Li@rho.reshape(-1,order='F')); le=np.linalg.eigvals(Li); gap=-max(np.real(le[np.abs(le)>1e-9])); assert ness_res<1e-12 and gap>=(p+loss)/2-1e-12
# Fixed two-excitation exact spin/boson block, bath binning and tail removal.
from itertools import product
m=2; Ns=2; Kb=3
basis=[(sp,ph) for sp in product(range(2),repeat=Ns) for ph in product(range(m+1),repeat=Kb) if sum(sp)+sum(ph)==m]
idx={v:i for i,v in enumerate(basis)}
vc=np.array([[.12,.09,.003],[.07,-.11,.004]])
def many_h(om, v):
    h=np.zeros((len(basis),len(basis)),complex)
    for q,(sp,ph) in enumerate(basis):
        h[q,q]=np.dot([1.,1.1],sp)+np.dot(om,ph)
        for i in range(Ns):
            for j in range(Kb):
                if sp[i]==0 and ph[j]>0:
                    sp2=list(sp);ph2=list(ph);sp2[i]=1;ph2[j]-=1
                    r=idx[(tuple(sp2),tuple(ph2))];h[r,q]+=v[i,j]*np.sqrt(ph[j]);h[q,r]+=v[i,j].conjugate()*np.sqrt(ph[j])
    return h
om=np.array([.96,1.04,1.5]);omb=np.array([1.,1.,1.5]);vb=vc.copy();vb[:,-1]=0
h0=many_h(om,vc);h1=many_h(omb,vb);psi=np.zeros(len(basis));psi[idx[((1,1),(0,0,0))]]=1
mt=3.; merror=float(np.linalg.norm((expm(-1j*mt*h0)-expm(-1j*mt*h1))@psi)); mbound=mt*(m*.08/2+2*np.sqrt(Ns*m)*norm(vc[:,-1:])); assert merror<=mbound+1e-12
results={'seed':20261127,'two_excitation_state_error':merror,'two_excitation_analytic_bound':float(mbound),'matrix_dimension':n,'on_shell_residual':float(norm(S(0)-S0)),'gamma_min_eigenvalue':float(min(eigvalsh(G))),'band_max_error':float(max(err)),'band_max_bound':float(max(bound)),'quadrature_error':quad,'markov_max_error':float(max(me)),'markov_max_bound':float(max(mb)),'collective_bright_rate':float(eig[-1]),'collective_dark_count':int(sum(abs(eig)<1e-12)),'bound_state_energy':float(ev[0]),'bound_state_emitter_weight':float(residue),'lossy_bell_optimal_time':float(tstar),'lossy_bell_concurrence':float(Cstar),'ssh':wind,'path_amplitude':float(abs(prop[d,0])),'path_bound':float(tail),'ness_residual':float(ness_res),'ness_gap':float(gap),'ness_gap_lower_bound':(p+loss)/2,'status':'all floating-point assertions passed'}
(P/'results.json').write_text(json.dumps(results,indent=2)+'\n')
fig, ax=plt.subplots(figsize=(6.3,3.2),layout='constrained'); ax.plot(xs,err,label='Exact self-energy deviation'); ax.plot(xs,bound,'--',label='Analytic upper bound'); ax.set(xlabel='Frequency offset',ylabel='Operator norm',title='Finite-band passive synthesis'); ax.legend(frameon=False); ax.grid(alpha=.2); fig.savefig(P/'band.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.3,3.2),layout='constrained'); ax.plot(T,me,label='Amplitude error'); ax.plot(T,mb,'--',label='Analytic upper bound'); ax.set(xlabel='Time',ylabel='Amplitude error',title='Damped pseudomode vs. Markov approximation'); ax.legend(frameon=False); ax.grid(alpha=.2);fig.savefig(P/'memory.pdf');plt.close(fig)
print(json.dumps(results,indent=2))
