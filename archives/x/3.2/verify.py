"""Finite-dimensional reproducibility tests, not interval certificates."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from pathlib import Path
import json, csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent

def root(s):
    return brentq(lambda t:2*t*np.arctanh(t)-s,0,1-1e-14,xtol=1e-14)

def check():
    rng=np.random.default_rng(712)
    minima=[]; baseline=[]; gain=[]
    for _ in range(1000):
        p,q=rng.dirichlet(np.ones(8),2)
        dp,dq=p*rng.normal(size=8),q*rng.normal(size=8)
        dp-=p*dp.sum(); dq-=q*dq.sum()
        m=(p+q)/2; u=(p-q)/(p+q); s=(dp+dq)/(p+q)
        a=rng.normal(size=(8,3)); a-=m@a
        V=a.T@(m[:,None]*a); d=m@(u[:,None]*a); g=m@(s[:,None]*a)
        J=np.sum((p-q)*np.log(p/q))/2
        t=root(J); c=m@(u*s); I=m@(s*s)
        G=np.array([[t*t,c],[c,I]])
        D=np.column_stack((d,g)); B=np.block([[V,D],[D.T,G]])
        minima.append(np.linalg.eigvalsh(B)[0]); baseline.append(t*t-m@(u*u))
        gain.append(np.linalg.eigvalsh(V-D@np.linalg.solve(G,D.T))[0])
    # CTMC: exact moment propagation via augmented tilted generator
    ct=[]
    for _ in range(60):
        n=5; k=np.exp(rng.uniform(-1,1,(n,n))); np.fill_diagonal(k,0)
        L=k.T-np.diag(k.sum(1)); A=L.copy(); A[-1]=1; b=np.zeros(n); b[-1]=1
        pi=np.linalg.solve(A,b); d=rng.normal(size=(n,n)); d=d-d.T
        L1=(k*d).T; L2=(k*d*d).T; Z=np.zeros_like(L)
        tau=float(rng.uniform(.1,3))
        aug=np.block([[L,Z,Z],[L1,L,Z],[L2,2*L1,L]])
        y=expm(tau*aug)@np.r_[pi,np.zeros(2*n)]
        mu=y[n:2*n].sum(); var=y[2*n:].sum()-mu**2
        a=(pi[:,None]*k)[np.triu_indices(n,1)]; b=(pi[:,None]*k).T[np.triu_indices(n,1)]
        C=tau*np.sum(a+b); I=tau*np.sum((a-b)**2/(a+b)); S=tau*np.sum((a-b)*np.log(a/b)); R=mu*mu/var
        bound=2*C*np.sqrt(R/C)*np.arctanh(np.sqrt(R/C))
        ct.append([I-R,S-2*I,S-bound])
    # Exact swap unitary: order |00>,|01>,|10>,|11> (hot first)
    ph=1/(1+np.exp(.5)); pc=1/(1+np.exp(2.)); H=np.zeros((4,4)); H[1,2]=H[2,1]=1
    U=expm(-1j*.8*H); init=np.kron([1-ph,ph],[1-pc,pc]); T=abs(U)**2
    P=init[2]*T[1,2]; Q=init[1]*T[2,1]; mu=P-Q; var=P+Q-mu*mu; sig=1.5*mu
    # TPM NOT counterexample using exact Pauli pulse
    a=2.; u=np.tanh(a/2); sig_not=a*u; v=1-u*u
    # exact sharp two-bit construction at theta=0
    t=.65; p=np.array([(1+t)/4,(1+t)/4,(1-t)/4,(1-t)/4]); q=p[::-1]
    X=np.array([[1,1],[1,-1],[-1,1],[-1,-1]],float); m=(p+q)/2
    score=X[:,1]; Udir=(p-q)/(p+q); V=X.T@(m[:,None]*X); D=np.column_stack((m@(Udir[:,None]*X),m@(score[:,None]*X)))
    G=np.diag([t*t,1]); eq=np.max(np.abs(V-D@np.linalg.solve(G,D.T)))
    # Memory collision: two sequential partial swaps with SAME reservoir qubit, inverse restores input
    U1=expm(-1j*.61*H); U2=expm(1j*.61*H); rho=np.diag(init); f=U2@U1@rho@U1.conj().T@U2.conj().T
    result=dict(seed=712,random_record_cases=1000,min_block_eigenvalue=float(min(minima)),min_q_slack=float(min(baseline)),min_schur_eigenvalue=float(min(gain)),markov_cases=len(ct),min_markov_slacks=np.min(ct,axis=0).tolist(),swap_mean=float(mu),swap_variance=float(var),swap_sigma=float(sig),swap_dft_residual=float(abs(np.log(P/Q)-1.5)),swap_unitarity_error=float(np.linalg.norm(U.conj().T@U-np.eye(4))),swap_TUR_product=float(sig*var/mu**2),NOT_TUR_product=float(sig_not*v/u**2),NOT_sigma=float(sig_not),equality_error=float(eq),memory_echo_error=float(np.linalg.norm(f-rho)),optimal_swap_phase=float(brentq(lambda x:np.tan(x)-2*x,.1,1.56)))
    assert min(minima)>-1e-10 and min(gain)>-1e-10 and np.min(ct)>-1e-10
    assert result['NOT_TUR_product']<2 and eq<1e-12 and result['memory_echo_error']<1e-12
    (ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
    # analytic curves; finite numerical samples are not proofs
    fig,ax=plt.subplots(1,2,figsize=(8,3.25),layout='constrained')
    r=np.linspace(.002,9.8,400); C=10
    ax[0].plot(r,2*r,label='Classical TUR'); ax[0].plot(r,2*C*np.sqrt(r/C)*np.arctanh(np.sqrt(r/C)),label='Activity-resolved')
    ax[0].set(xlabel='Precision R',ylabel='Dimensionless entropy',title='Fixed expected activity C = 10'); ax[0].legend(fontsize=8); ax[0].grid(alpha=.2)
    a=np.linspace(.015,6,400); ax[1].plot(a,2*a/np.sinh(a),label='Unitary NOT (TPM)'); ax[1].axhline(2,ls='--',label='Stationary Markov floor'); ax[1].set(xlabel='Thermal gap $\\beta\\epsilon$',ylabel='Entropy × relative variance',title='Finite-time counterexample'); ax[1].legend(fontsize=8); ax[1].grid(alpha=.2)
    fig.savefig(ROOT/'frontiers.pdf'); plt.close(fig)
if __name__=='__main__': check()
