"""Deterministic finite-dimensional checks; no external solver, no measured data.
Run: python code/verify_r02.py (from any directory). Energies in hopping units.
Analytic results in manuscript; floats are consistency tests, not interval certificates.
"""
from pathlib import Path
import json, sys, platform
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from transport import chiral_r01
ROOT=Path(__file__).resolve().parents[1]
V=ROOT/'verification'; F=ROOT/'figures'
rng=np.random.default_rng(20261201)
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1.,-1.]); j=1j*sy

def nrm(a): return float(np.linalg.norm(a,2))
def dual(a,J): return J@a.T@J.conj().T
def scattering(m,n,g,U=None):
    D=np.zeros((2*n,2*m)); k=min(m,n)
    tau=np.repeat(np.clip(g/2-np.arange(k),0,1),2)
    D[:2*k,:2*k]=np.diag(np.sqrt(tau))
    RL=np.diag(np.sqrt(np.clip(1-np.diag(D.T@D),0,1))); RR=np.diag(np.sqrt(np.clip(1-np.diag(D@D.T),0,1)))
    if U is None: U=np.eye(2*n)[:,list(range(0,2*n,2))+list(range(1,2*n,2))]
    A=np.zeros((2*(m+n),2*(m+n)),complex); A[:2*m,:2*m]=np.eye(2*m); A[2*m:,2*m:]=U
    J=np.kron(np.eye(m+n),j)
    return A@np.block([[-RL,D.T],[D,RR]])@dual(A,J),J

def obs(S,m,n):
    t=S[2*m:,:2*m]; Q=t@t.conj().T; g=float(np.trace(Q).real); s=float(np.trace(np.kron(np.eye(n),sz)@Q).real)
    return g,s,s/g if g>1e-14 else 0.
def cap(n,g): return min(g,2*n-g,n-n%2)

def check_rectangular():
    res=dict(unitarity=0.,reciprocity=0.,saturation=0.,random_excess=0.,pairing=0.)
    for m in range(1,7):
        for n in range(1,7):
            for g0 in np.linspace(0,2*min(m,n),81):
                S,J=scattering(m,n,g0); g,s,_=obs(S,m,n)
                res['unitarity']=max(res['unitarity'],nrm(S@S.conj().T-np.eye(len(S))))
                res['reciprocity']=max(res['reciprocity'],nrm(S-dual(S,J)))
                res['saturation']=max(res['saturation'],abs(s-cap(n,g)),abs(g-g0))
            for _ in range(20):
                U,_=np.linalg.qr(rng.normal(size=(2*n,2*n))+1j*rng.normal(size=(2*n,2*n)))
                S,J=scattering(m,n,rng.uniform(0,2*min(m,n)),U); g,s,_=obs(S,m,n)
                t=S[2*m:,:2*m]; q=np.linalg.eigvalsh(t@t.conj().T)
                res['random_excess']=max(res['random_excess'],abs(s)-cap(n,g)); res['pairing']=max(res['pairing'],float(max(abs(q[::2]-q[1::2]))))
    assert max(res.values())<1e-10
    return res

def check_band():
    m,n=1,2; S0,J=scattering(m,n,2); S0*=np.exp(.31j); I=np.eye(6)
    H0=-.5j*np.linalg.solve(I-S0,I+S0)
    assert nrm(H0-H0.conj().T)<1e-12 and nrm(H0-J@H0.conj()@J.conj().T)<1e-12
    # For spin-flip/mode-sorting witness H0 is dimensionless. B=1 is half-width.
    B=1.; energies=np.linspace(-B,B,401); rows=[]; maxviol=0.; records=[]
    for gamma in [8.,16.,32.,64.,128.,256.]:
        vals=[]; delta=4*B/gamma
        for E in energies:
            S=I-1j*gamma*np.linalg.solve(E*I-gamma*H0+.5j*gamma*I,I)
            g,s,p=obs(S,m,n); vals.append((g/2,p))
            maxviol=max(maxviol, nrm(S-S0)-4*abs(E)/gamma, 1-delta**2-g/2, 1-2*delta**2/(1-delta**2)-p, nrm(S@S.conj().T-I))
        vals=np.array(vals); records.append(dict(gamma=gamma,min_throughput=float(vals[:,0].min()),min_P=float(vals[:,1].min()),guaranteed_throughput=1-delta**2,guaranteed_P=1-2*delta**2/(1-delta**2)))
        rows.append(vals)
    # Spectral weight identity: evaluate integral through exact Lyapunov solve in eigenbasis.
    # H=gamma H0, Gamma=gamma I, W_L and W_R are canonical columns times sqrt(gamma).
    eig,U=np.linalg.eigh(H0); WL=I[:,:2]; WR=I[:,2:]; L=U.conj().T@WL; R=WR.conj().T@U
    # time integral of |sum_a R_ia L_aj exp(-it eig_a -t/2)|^2, gamma=1
    C=np.einsum('ia,aj->ija',R,L); K=1/(1+1j*(eig[:,None]-eig[None,:])); spectral=float(2*np.pi*np.einsum('ija,ab,ijb->',C,K,C.conj()).real)
    assert spectral<=2*np.pi*2+1e-10 and maxviol<1e-10
    fig,ax=plt.subplots(1,2,figsize=(9,3.5),layout='constrained')
    for k in [0,2,4,5]:
        ax[0].plot(energies,rows[k][:,0],label=f'gamma={records[k]["gamma"]:g}'); ax[1].plot(energies,rows[k][:,1])
    for a,y in zip(ax,['Incident throughput','Spin polarization']): a.set(xlabel='Energy / hopping unit',ylabel=y); a.grid(alpha=.25)
    ax[0].legend(fontsize=8); fig.savefig(F/'bandwidth.pdf'); plt.close(fig)
    return dict(records=records,max_violation=maxviol,spectral_weight=spectral,spectral_bound=4*np.pi)

def check_environment():
    # Full isometric map with two spin channels per ancillary label. Sort input eigenvalues to spin-up outputs.
    maxerr=0.; examples=[]
    for d in range(1,9):
        for _ in range(60):
            p=rng.dirichlet(np.ones(d)); w=np.sort(np.repeat(p/2,2))[::-1]
            predicted=float(2*w[:d].sum()-1)
            U=np.eye(2*d)[:,list(range(0,2*d,2))+list(range(1,2*d,2))]
            rho=U@np.diag(w)@U.T
            observed=float(np.trace(np.kron(np.eye(d),sz)@rho)); maxerr=max(maxerr,abs(predicted-observed))
    for p in [.5,.6,.8,.99,1.]: examples.append([p,2*p-1])
    # d=2 extended in/out, exactly unitary reciprocal scattering with pure initial ancilla.
    S,J=scattering(2,2,4,U=np.eye(4)[:,[0,2,1,3]])
    t=S[4:,:4]; rho=t@np.diag([.5,.5,0,0])@t.conj().T
    assert abs(np.trace(rho)-1)<1e-12 and abs(np.trace(np.kron(np.eye(2),sz)@rho)-1)<1e-12
    assert nrm(S-dual(S,J))<1e-12
    return dict(cases=480,max_error=maxerr,examples=examples,pure_witness_P=1.,pure_witness_throughput=1.,bath_excited_probability=float(np.trace(rho[2:,2:]).real))

def check_entropy():
    worst=0.; max_balance=0.; rng2=np.random.default_rng(742)
    for _ in range(500):
        d=int(rng2.integers(2,15)); U,_=np.linalg.qr(rng2.normal(size=(d,d))+1j*rng2.normal(size=(d,d)))
        M=abs(U)**2; f=rng2.uniform(.01,.99,d); a=np.log(f/(1-f)); jvec=f-M@f
        sig=float(a@jvec); rhs=2*float(jvec@jvec); pair=2*float(np.sum(M*(f[:,None]-f[None,:])**2))
        worst=max(worst,rhs-pair,pair-sig); max_balance=max(max_balance,abs(jvec.sum()))
    assert worst<1e-10 and max_balance<1e-10
    return dict(cases=500,max_violation=worst,max_particle_balance_residual=max_balance)

def check_projection():
    worst=0.; maxerr=0.
    for _ in range(200):
        n=3; q=4; A=rng.normal(size=(n,n)); A=(A+A.T)/2
        C=7*np.eye(q); B=rng.normal(size=(n,q))*.1; E=.4+.3j
        H=np.block([[A,B],[B.T,C]]); G=np.linalg.inv(E*np.eye(n+q)-H)[:n,:n]; G0=np.linalg.inv(E*np.eye(n)-A)
        gap=np.min(abs(np.linalg.eigvalsh(C)-E)); eps=nrm(B)**2/gap; denom=1-nrm(G0)*eps
        assert denom>0
        bound=nrm(G0)**2*eps/denom; err=nrm(G-G0)
        F=E*np.eye(n)-A-B@np.linalg.solve(E*np.eye(q)-C,B.T)
        maxerr=max(maxerr,nrm(G-np.linalg.inv(F))); worst=max(worst,err-bound)
    assert worst<1e-10 and maxerr<1e-10
    return dict(cases=200,max_violation=worst,schur_residual=maxerr)

def fock_checks():
    # 4 distinguishable sites, two spin orbitals each; noncoplanar finite synthetic junction.
    # Full 256-state Fock space, not a mean-field or material fit.
    norb=8; dim=2**norb
    def c(k):
        C=np.zeros((dim,dim),complex)
        for b in range(dim):
            if b&(1<<k): C[b^(1<<k),b]=(-1)**((b&((1<<k)-1)).bit_count())
        return C
    cs=[c(k) for k in range(norb)]; nums=[np.diag(C.conj().T@C).real for C in cs]
    # Mirror across x=0: axial vectors transform by diag(1,-1,-1).
    pos=np.array([[0.,0.,0.],[1.,.2,.5],[-.4,1.2,.8],[.7,.6,1.6]])
    def one(chi):
        r=pos.copy();r[:,0]*=chi; h=np.zeros((8,8),complex)
        for a in range(4): h[2*a:2*a+2,2*a:2*a+2]=(.13*a)*np.eye(2)
        for a,b in [(0,1),(1,2),(2,3),(0,2),(0,3),(1,3)]:
            v=np.cross(r[a]-r.mean(axis=0),r[b]-r.mean(axis=0)); v/=np.linalg.norm(v)
            B=-.7*np.eye(2)+.19j*(v[0]*sx+v[1]*sy+v[2]*sz)
            h[2*a:2*a+2,2*b:2*b+2]=B;h[2*b:2*b+2,2*a:2*a+2]=B.conj().T
        return h
    hp,hm=one(1),one(-1); J=np.kron(np.eye(4),j); X=np.kron(np.eye(4),sx)
    Hs=[]; spect=[]; spin=[]; dos=[]
    for h1 in [hp,hm]:
        H=np.zeros((dim,dim),complex)
        for a in range(norb):
            for b in range(norb):
                if abs(h1[a,b])>1e-15: H+=h1[a,b]*(cs[a].conj().T@cs[b])
        H+=np.diag(sum(1.3*nums[2*k]*nums[2*k+1] for k in range(4)))
        Ns=np.sum(nums,axis=0); e,U=np.linalg.eigh(H-.2*np.diag(Ns)); p=np.exp(-1.7*(e-e[0]));p/=p.sum()
        z=np.sum([nums[2*k]-nums[2*k+1] for k in range(4)],axis=0)
        spin.append(float(p@(abs(U)**2).T@z)); spect.append(e)
        # thermal local addition+removal spectral weight: sum_{a,b}(p_a+p_b)|<a|c|b>|^2=1
        C=U.conj().T@cs[0]@U; dos.append(float(np.sum((p[:,None]+p[None,:])*abs(C)**2)))
        Hs.append(H)
    res=dict(fock_dimension=dim,TR_one_body=nrm(hp-J@hp.conj()@J.conj().T),mirror_one_body=nrm(hm-X@hp@X.conj().T),spectral_mirror=float(np.max(abs(spect[0]-spect[1]))),gibbs_spin=spin,spectral_sum_rule=dos,hermiticity=max(nrm(H-H.conj().T) for H in Hs))
    assert max(res['TR_one_body'],res['mirror_one_body'],res['spectral_mirror'],res['hermiticity'],max(abs(x) for x in spin),max(abs(x-1) for x in dos))<1e-10
    return res

def main():
    r01=chiral_r01(); (V/'r01_local.json').write_text(json.dumps(r01,indent=2)+'\n')
    # Save original helical spectrum as an actual reproduced numerical result.
    a=np.array(r01['samples']); fig,ax=plt.subplots(2,1,figsize=(6.5,5.0),sharex=True,layout='constrained')
    ax[0].plot(a[:,0],a[:,1]); ax[0].set_ylabel('Conductance (e²/h)'); ax[1].plot(a[:,0],a[:,2],label='chi=+1'); ax[1].plot(a[:,0],a[:,4],ls='--',label='chi=-1'); ax[1].set(xlabel='Energy / hopping unit',ylabel='Spin polarization'); ax[1].legend()
    for b in ax:b.grid(alpha=.25)
    fig.savefig(F/'helix_local.pdf'); plt.close(fig)
    result=dict(environment=dict(python=sys.version,numpy=np.__version__,matplotlib=matplotlib.__version__,platform=platform.platform(),seed=20261201),rectangular=check_rectangular(),bandwidth=check_band(),ancilla=check_environment(),entropy=check_entropy(),projection=check_projection(),many_body=fock_checks())
    (V/'r02_local.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
if __name__=='__main__':main()
