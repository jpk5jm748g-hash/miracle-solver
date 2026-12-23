"""R04 numerical verification: ordinary local linear algebra; not interval arithmetic.
Exact formulas for the Fermi-resource relaxation and finite Fock/Davies checks.
All model energies in a common arbitrary energy unit, k_B=hbar=1.
"""
from pathlib import Path
from itertools import combinations
import json, platform
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq, linprog
from scipy.linalg import block_diag
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from verify_r02 import scattering
ROOT=Path(__file__).resolve().parents[1]; V=ROOT/'verification'; F=ROOT/'figures'
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1.,-1.]); j=1j*sy

def fermi_integral(r,T,d): # integral w over [-r,r]; d=mu_L-mu_R
    a=d/2
    def F(x): return T*(np.logaddexp(0,(-a-x)/T)-np.logaddexp(0,(a-x)/T))
    return float(F(r)-F(-r))
def envelope(g,n): return np.minimum(np.minimum(g,2*n-g),n-n%2)
def relaxation(m,n,C,T,d,alpha,beta):
    K=2*min(m,n); L=n-n%2; a=min(K,L); b=min(K,2*n-L)
    lengths=np.array([a,b-a,K-b],float); slopes=np.array([alpha+beta,alpha,alpha-beta],float)
    active=(lengths>0)&(slopes>0); lengths=lengths[active]; slopes=slopes[active]
    if not len(lengths) or C<=0: return dict(charge=0.,spin=0.,cost=0.,objective=0.,lambda_=0.,radii=[])
    A=d/(2*T); w0=np.tanh(A/2)
    def radii(lam):
        return T*np.arccosh(np.maximum(1,np.sinh(A)*slopes/lam-np.cosh(A)))
    hi=float(max(slopes)*w0); lo=hi*np.exp(-min(700.,C/(2*T*min(lengths))+10))
    lam=brentq(lambda l:2*lengths@radii(l)-C,lo,hi,xtol=1e-15,rtol=1e-14)
    r=radii(lam); W=np.array([fermi_integral(x,T,d) for x in r]); J=float(lengths@W)
    # Segment spin slopes +1,0,-1; retain original indices.
    S=float((lengths*np.array([1,0,-1])[active])@W)
    return dict(charge=J,spin=S,cost=float(2*lengths@r),objective=alpha*J+beta*S,lambda_=lam,radii=r.tolist())

def resource_check():
    # Independent piecewise-constant LP on [-12,12], midpoint quadrature.
    cases=[]; worst=0.; costerr=0.; lpmax=0.
    for m,n in [(1,1),(1,2),(2,2),(2,3),(3,5)]:
        for alpha,beta in [(1.,0.),(1.,.4),(.4,1.),(0.,1.)]:
            T=.7; d=2.; C=4.; K=2*min(m,n); a=min(K,n-n%2); b=min(K,2*n-(n-n%2))
            r=relaxation(m,n,C,T,d,alpha,beta); costerr=max(costerr,abs(r['cost']-C)) if r['radii'] else costerr
            E=np.linspace(-12,12,2401); de=E[1]-E[0]; w=expit((d/2-E)/T)-expit((-d/2-E)/T)
            caps=np.repeat([a,b-a,K-b],len(E)); obj=np.concatenate([(alpha+beta)*w,alpha*w,(alpha-beta)*w])*de
            # Nested segments automatically optimal since slopes are decreasing (ties harmless).
            lp=linprog(-obj,A_ub=np.ones((1,len(obj)))*de,b_ub=[C],bounds=list(zip(np.zeros_like(caps),caps)),method='highs')
            assert lp.success
            # Pointwise numerical dual provides continuous upper bound independent of LP grid.
            gap=float(-lp.fun-r['objective']); lpmax=max(lpmax,abs(gap)); worst=max(worst,gap)
            cases.append(dict(m=m,n=n,alpha=alpha,beta=beta,**r,midpoint_lp=float(-lp.fun),lp_minus_analytic=gap))
    assert costerr<1e-9 and lpmax<3e-5
    fig,ax=plt.subplots(figsize=(6.5,3.7),layout='constrained')
    for m,n in [(1,2),(2,2),(2,3),(3,5)]:
        vals=[relaxation(m,n,4,.7,2,1,beta) for beta in np.linspace(0,5,251)]
        ax.plot([v['charge'] for v in vals],[v['spin'] for v in vals],'.-',ms=1,label=f'm={m}, n={n}')
    ax.set(xlabel='Weighted excess charge integral (energy units)',ylabel='Weighted spin integral (energy units)',title='Fixed-budget Fermi-weighted relaxation');ax.legend(fontsize=8);ax.grid(alpha=.25)
    fig.savefig(F/'fermi_pareto_r04.pdf');plt.close(fig)
    return dict(cases=cases,max_cost_error=costerr,max_abs_midpoint_lp_difference=lpmax,max_lp_minus_exact=worst)

def fock_lift():
    S,J=scattering(1,2,2.); M=len(S); D=2**M
    # Full fermionic Fock lift, determinants of every equal-number minor.
    U=np.zeros((D,D),complex); occ=[[i for i in range(M) if x>>i&1] for x in range(D)]
    for a,A in enumerate(occ):
        for b,B in enumerate(occ):
            if len(A)==len(B):U[a,b]=np.linalg.det(S[np.ix_(A,B)]) if A else 1.
    errs=[]; rows=[]
    for l,r in [(.8,.2),(.5,.5),(.2,.8),(.99,.01),(.61,.53)]:
        f=np.array([l,l,r,r,r,r]); p=np.array([np.prod([f[i] if i in A else 1-f[i] for i in range(M)]) for A in occ]); q=abs(U)**2@p
        obs=np.array([[i in A for i in range(M)] for A in occ],int).T@q
        ref=(abs(S)**2@f); errs.append(float(np.max(abs(obs-ref))))
        rows.append(dict(fL=l,fR=r,drain_excess_number=float(np.sum(obs[2:]-r)),drain_spin_excess=float(np.array([1,-1,1,-1])@obs[2:]),probability_sum=float(q.sum())))
    un=float(np.linalg.norm(U.conj().T@U-np.eye(D),2));assert un<1e-12 and max(errs)<1e-12
    return dict(fock_dimension=D,unitary_residual=un,max_covariance_error=max(errs),rows=rows)

def davies():
    # Six modes, full interacting Fock space. TR-even triangular spin-dependent hopping.
    M=6; D=2**M; cs=[]
    for k in range(M):
        c=np.zeros((D,D),complex)
        for b in range(D):
            if b>>k&1:c[b^(1<<k),b]=(-1)**((b&((1<<k)-1)).bit_count())
        cs.append(c)
    ns=[c.conj().T@c for c in cs]; h=np.zeros((M,M),complex)
    for a,e in enumerate([-.35,.12,.55]):h[2*a:2*a+2,2*a:2*a+2]=e*np.eye(2)
    for a,b,t,v in [(0,1,.7,[.12,.05,.20]),(1,2,.54,[-.08,.19,.11]),(2,0,.32,[.14,-.13,.09])]:
        B=-t*np.eye(2)+1j*sum(x*p for x,p in zip(v,[sx,sy,sz]));h[2*a:2*a+2,2*b:2*b+2]=B;h[2*b:2*b+2,2*a:2*a+2]=B.conj().T
    H=sum(h[i,k]*cs[i].conj().T@cs[k] for i in range(M) for k in range(M) if h[i,k]!=0)
    H+=sum(u*ns[2*a]@ns[2*a+1] for a,u in enumerate([.85,.63,.72]))+.17*(ns[0]+ns[1])@(ns[4]+ns[5])
    # Many-body time reversal by exterior powers of one-particle j.
    occ=[[i for i in range(M) if x>>i&1] for x in range(D)]; J1=np.kron(np.eye(3),j); JT=np.zeros((D,D),complex)
    for a,A in enumerate(occ):
        for b,B in enumerate(occ):
            if len(A)==len(B):JT[a,b]=np.linalg.det(J1[np.ix_(A,B)]) if A else 1
    trerr=float(np.linalg.norm(H-JT@H.conj()@JT.conj().T,2));assert trerr<1e-12
    # Diagonalize each particle number sector, group energy-degenerate states (Kramers pairs).
    Es=[]; Us=[]; Ns=[]
    for N in range(M+1):
        ids=np.array([x for x in range(D) if len(occ[x])==N]); e,u=np.linalg.eigh(H[np.ix_(ids,ids)])
        for k in range(len(e)):
            if k==0 or abs(e[k]-e[k-1])>1e-9:
                Es.append(float(e[k]));Ns.append(N);Us.append([])
            vec=np.zeros(D,complex);vec[ids]=u[:,k];Us[-1].append(vec)
    Us=[np.array(u).T for u in Us]; dims=[u.shape[1] for u in Us]; offsets=np.cumsum([0]+[d*d for d in dims]); L=np.zeros((offsets[-1],offsets[-1]),complex)
    # Build GKSL restricted to the invariant zero-frequency (H,N) sector.
    leads=[(0,0,.24),(0,1,.04),(1,2,.21),(1,1,.06)] # all spatial orbitals covered, spin symmetric
    mus=[.8,-.8]; T=.7; jumps=[]
    def add(a,b,K,rate,lab,deltaN,spin):
        if np.linalg.norm(K)<1e-12:return
        K=K*np.sqrt(rate); A=K.conj().T@K; da,db=dims[a],dims[b]; sa=slice(offsets[a],offsets[a+1]); sb=slice(offsets[b],offsets[b+1]);
        L[sa,sb]+=np.kron(K.conj(),K); L[sb,sb]-=.5*(np.kron(np.eye(db),A)+np.kron(A.T,np.eye(db)))
        jumps.append((a,b,A,lab,deltaN,spin))
    for lead,site,gamma in leads:
        for spin in [0,1]:
            C=cs[2*site+spin];
            for a in range(len(Es)):
                for b in range(len(Es)):
                    if Ns[a]!=Ns[b]+1:continue
                    K=Us[a].conj().T@C.conj().T@Us[b]; delta=Es[a]-Es[b]; f=expit((mus[lead]-delta)/T); s=1-2*spin
                    add(a,b,K,gamma*f,lead,1,s);add(b,a,K.conj().T,gamma*(1-f),lead,-1,-s)
    # Bosonic thermal bath with time-even density operator; KMS rate k(d)/k(-d)=exp(-d/T).
    B=ns[2]+ns[3]
    for a in range(len(Es)):
        for b in range(len(Es)):
            if Ns[a]!=Ns[b]:continue
            delta=Es[a]-Es[b]; rate=.05*(T if abs(delta)<1e-10 else delta/np.expm1(delta/T))
            add(a,b,Us[a].conj().T@B@Us[b],rate,2,0,0)
    trace=np.concatenate([np.eye(d).reshape(-1,order='F') for d in dims]); traceerr=float(np.max(abs(trace@L))); A=L.copy();A[0]=trace;rhs=np.zeros(len(A),complex);rhs[0]=1
    x=np.linalg.solve(A,rhs);rho=np.zeros((D,D),complex);blocks=[]
    for k,U in enumerate(Us):
        b=x[offsets[k]:offsets[k+1]].reshape((dims[k],dims[k]),order='F');blocks.append(b);rho+=U@b@U.conj().T
    currents=np.zeros((3,3));
    for a,b,A,lab,dN,s in jumps:
        r=float(np.trace(A@blocks[b]).real);currents[lab]+=[dN*r,(Es[a]-Es[b])*r,s*r]
    eig=np.linalg.eigvalsh(rho); residual=float(np.linalg.norm(L@x)); trs=float(np.linalg.norm(rho-JT@rho.conj()@JT.conj().T,2)); balances=currents.sum(axis=0); entropy=float((-currents[:,1].sum()+np.array(mus)@currents[:2,0])/T)
    assert traceerr<1e-10 and residual<1e-10 and trs<1e-10 and min(eig)>0 and max(abs(currents[:,2]))<1e-10 and max(abs(balances[:2]))<1e-10 and entropy>0
    return dict(fock_dimension=D,energy_number_groups=len(Es),secular_block_dimension=int(offsets[-1]),jump_terms=len(jumps),H_TR_residual=trerr,trace_preservation_residual=traceerr,stationary_residual=residual,steady_TR_residual=trs,min_density_eigenvalue=float(min(eig)),currents_into_system_N_E_spin=currents.tolist(),balance_N_E=balances[:2].tolist(),entropy_production_kB_per_time=entropy,parameters=dict(T=T,mus=mus,contacts=leads))

def main():
    out=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,resource=resource_check(),fock=fock_lift(),davies=davies());(V/'r04_local.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({**out,'resource':{k:v for k,v in out['resource'].items() if k!='cases'}},indent=2))
if __name__=='__main__':main()
