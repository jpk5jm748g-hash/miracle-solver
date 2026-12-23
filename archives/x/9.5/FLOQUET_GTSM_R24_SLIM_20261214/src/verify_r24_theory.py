"""R24 finite-matrix diagnostics of diagonal Gibbs MGF and inverse-pinching bound.
Numerical frequency grouping; not asymptotic or interval certification.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['MKL_NUM_THREADS']='1'
import numpy as np, scipy.linalg as la, scipy.special as sc, json, itertools
from verify_r20 import matrices,symbasis,groups,J,g,h,GAMMA,ROOT
from verify_r22_theory import spectral

def gibbs_mgf(N,beta=.4):
    H,T,fs=matrices(N);E,V,k,*_=symbasis(H,T,N);d=len(E);A=sum(fs[1::2]);ae=np.diag(V.conj().T@A@V).real/N;logp=-beta*E-sc.logsumexp(-beta*E);p=np.exp(logp);a=float(p@ae);logZ=sc.logsumexp(-beta*E);out=[]
    # Check exact Peierls upper and curvature (thermal variance, not just diagonal variance).
    for s in [-.4,-.2,-.1,.1,.2,.4]:
        Es,W=la.eigh(-beta*H+s*A);ls=sc.logsumexp(Es);q=np.exp(Es-ls);B=W.conj().T@A@W;avg=q@np.diag(B).real;var=float(np.sum(q[None,:]*abs(B)**2)-avg*avg)
        diff=Es[:,None]-Es[None,:];qi=q[:,None];qj=q[None,:];near=abs(diff)<1e-9;lm=np.empty_like(diff);np.divide(qi-qj,diff,out=lm,where=~near);lm[near]=np.broadcast_to(qi,diff.shape)[near];curv=float(np.sum(lm*abs(B)**2)-avg*avg)
        lhs=float(sc.logsumexp(logp+s*N*(ae-a)));rhs=float(ls-logZ-s*N*a);assert lhs<=rhs+1e-10 and curv<=var+1e-9 and curv>=-1e-9
        out.append(dict(s=s,diagonal_log_mgf=lhs,pressure_upper=rhs,Kubo_Mori_curvature=curv,ordinary_variance=var))
    return dict(N=N,beta=beta,mean=a,tests=out)

def low_pauli(N):
    H,T,fs=matrices(N);E,V,k,*_=symbasis(H,T,N);d=len(E);A=V.conj().T@fs[1]@V;delta=(E[:,None]-E[None,:]).ravel();gs=groups(delta);labels=np.empty(d*d,dtype=np.int64)
    for i,grp in enumerate(gs):labels[grp]=i
    AV=A.ravel()/d;ng=len(gs)
    # Weight 1 and weight 2 in the X,Z Pauli anticommutation metric.
    def weight(P):
        B=V.conj().T@P@V;x=B.ravel().conj()*AV;z=np.bincount(labels,weights=x.real,minlength=ng)+1j*np.bincount(labels,weights=x.imag,minlength=ng);return float(np.vdot(z,z).real)
    w1=sum(weight(F) for F in fs);w2=0.
    for i in range(N):w2+=weight(1j*fs[2*i]@fs[2*i+1])
    for i,j in itertools.combinations(range(N),2):
        for a,b in itertools.product(range(2),repeat=2):w2+=weight(fs[2*i+a]@fs[2*j+b])
    W=float(np.vdot(A,A).real/d);assert w1+w2<=W+1e-8
    bound=(w1+w2/2+max(0,W-w1-w2)/3)/(2*GAMMA);r=spectral(N,0.);assert r['resolvent']<=bound+1e-8
    return dict(N=N,beta=0.,weight1_time_average=w1,weight2_time_average=w2,total=W,resolvent=r['resolvent'],upper_inverse_pinching=bound,lower_inverse_cap=W/(4*GAMMA*N))

if __name__=='__main__':
    out={'scope':'finite matrix diagnostics, numerical frequency grouping only','pressure':[],'pauli':[]};path=ROOT/'results/r24_theory.json'
    for n in [4,6,8]:
        out['pressure'].append(gibbs_mgf(n));path.write_text(json.dumps(out,indent=2));print('PRESSURE',n,flush=True)
    for n in [4,6,8]:
        out['pauli'].append(low_pauli(n));path.write_text(json.dumps(out,indent=2));print('PAULI',out['pauli'][-1],flush=True)
