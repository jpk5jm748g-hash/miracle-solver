import numpy as np, json

def chiral_r01():
    sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1.])
    I2=np.eye(2); j=1j*sy
    rng=np.random.default_rng(20261128)
    def norm(x): return float(np.linalg.norm(x,2))
    def dual(x,J): return J@x.T@J.conj().T
    def obs(t,n):
        q=t@t.conj().T; g=float(np.trace(q).real)
        s=float(np.trace(np.kron(np.eye(n),sz)@q).real)
        return g,s,s/g if g>1e-14 else 0.
    def cap(g,n): return min(g,2*n-g,n-(n%2))
    def make(tau,U):
        n=len(tau)//2; J=np.kron(np.eye(n),j); J2=np.kron(np.eye(2),J)
        D=np.diag(np.sqrt(tau)); R=np.diag(np.sqrt(1-tau)); Z=np.zeros_like(U)
        A=np.block([[np.eye(2*n),Z],[Z,U]])
        S=A@np.block([[-R,D],[D,R]])@dual(A,J2)
        return S,J2
    worst=dict(unitarity=0.,reciprocity=0.,bound_excess=0.,saturation_error=0.,pair_error=0.)
    endpoints=[]
    for n in range(1,7):
        ix=list(range(0,2*n,2))+list(range(1,2*n,2))
        U=np.eye(2*n)[:,ix]
        for g0 in np.linspace(0,2*n,161):
            tau=np.repeat(np.clip(g0/2-np.arange(n),0,1),2)
            S,J=make(tau,U); t=S[2*n:,:2*n]; g,s,p=obs(t,n)
            worst['saturation_error']=max(worst['saturation_error'],abs(s-cap(g,n)))
            worst['unitarity']=max(worst['unitarity'],norm(S@S.conj().T-np.eye(4*n)))
            worst['reciprocity']=max(worst['reciprocity'],norm(S-dual(S,J)))
            if abs(g0-n)<1e-12: endpoints.append([n,g,s,p])
        for k in range(100):
            z=rng.normal(size=(2*n,2*n))+1j*rng.normal(size=(2*n,2*n)); U,_=np.linalg.qr(z)
            tau=np.repeat(np.sort(rng.random(n))[::-1],2); S,J=make(tau,U)
            t=S[2*n:,:2*n]; g,s,p=obs(t,n)
            eig=np.linalg.eigvalsh(t@t.conj().T)
            worst['pair_error']=max(worst['pair_error'],float(np.max(abs(eig[::2]-eig[1::2]))))
            worst['bound_excess']=max(worst['bound_excess'],abs(s)-cap(g,n))
            worst['unitarity']=max(worst['unitarity'],norm(S@S.conj().T-np.eye(4*n)))
            worst['reciprocity']=max(worst['reciprocity'],norm(S-dual(S,J)))
    # Cayley inverse, W=I, real energy E=0 (dimensionless).
    S,J=make(np.array([1.,1.,0.,0.]),np.eye(4)[:,[0,2,1,3]])
    S=np.exp(0.31j)*S; I=np.eye(8)
    H=-0.5j*np.linalg.solve(I-S,I+S); Sc=I-1j*np.linalg.solve(-H+0.5j*I,I)
    cayley=dict(hermitian=norm(H-H.conj().T),TR=norm(H-J@H.conj()@J.conj().T),reconstruction=norm(S-Sc),g_spin_P=obs(Sc[4:,:4],2))
    # Helical ladder, two orbitals each end, WBL leads.
    def ladder(chi,lam,N=6):
        H=np.zeros((4*N,4*N),complex)
        def bond(a,b,B):
            H[2*a:2*a+2,2*b:2*b+2]=B
            H[2*b:2*b+2,2*a:2*a+2]=B.conj().T
        for l in range(N):
            for m in range(2):
                a=2*l+m; H[2*a:2*a+2,2*a:2*a+2]=(0.27*m+0.13*np.cos(l))*I2
                if l<N-1:
                    def pos(k):
                        th=0.87*k+1.4*m
                        return np.array([chi*(1+0.23*m)*np.cos(th),(1+0.23*m)*np.sin(th),0.65*k])
                    r=pos(l)+pos(l+1); r[2]=0
                    v=pos(l+1)-pos(l); nvec=np.cross(r,v); nvec/=np.linalg.norm(nvec)
                    bond(a,a+2,-(1-0.19*m)*I2+1j*lam*sum(x*p for x,p in zip(nvec,[sx,sy,sz])))
            bond(2*l,2*l+1,-0.37*I2)
        W=np.zeros((4*N,8),complex); W[:4,:4]=np.sqrt(0.8)*np.eye(4); W[-4:,4:]=np.sqrt(0.8)*np.eye(4)
        return H,W
    hplus,w=ladder(1,.15); hminus,_=ladder(-1,.15); hzero,_=ladder(1,0.)
    Jc=np.kron(np.eye(hplus.shape[0]//2),j); Jl=np.kron(np.eye(4),j)
    V=np.kron(np.eye(hplus.shape[0]//2),sx)
    def scatter(H,E):
        return np.eye(8)-1j*w.conj().T@np.linalg.solve(E*np.eye(len(H))-H+.5j*w@w.conj().T,w)
    helix=dict(TR=norm(hplus-Jc@hplus.conj()@Jc.conj().T),mirror=norm(hminus-V@hplus@V.conj().T),unitarity=0.,reciprocity=0.,mirror_P=0.,zero_SOC_P=0.,max_abs_P=0.,equilibrium_flux=0.)
    samples=[]
    for E in np.linspace(-2.5,2.5,101):
        A=scatter(hplus,E); B=scatter(hminus,E); C=scatter(hzero,E)
        g,s,p=obs(A[4:,:4],2); gm,sm,pm=obs(B[4:,:4],2)
        helix['unitarity']=max(helix['unitarity'],norm(A@A.conj().T-np.eye(8)))
        helix['reciprocity']=max(helix['reciprocity'],norm(A-dual(A,Jl)))
        helix['mirror_P']=max(helix['mirror_P'],abs(p+pm))
        helix['zero_SOC_P']=max(helix['zero_SOC_P'],abs(obs(C[4:,:4],2)[2]))
        helix['max_abs_P']=max(helix['max_abs_P'],abs(p))
        helix['equilibrium_flux']=max(helix['equilibrium_flux'],norm((A@A.conj().T-np.eye(8))[4:,4:]))
        samples.append([float(E),g,p,gm,pm])
    assert max(worst.values())<1e-10
    assert max(cayley[k] for k in ['hermitian','TR','reconstruction'])<1e-10
    assert max(v for k,v in helix.items() if k!='max_abs_P')<1e-9
    return dict(seed=20261128,grid_cases=966,random_cases=600,helix_cases=101,residuals=worst,half_throughput=endpoints,cayley=cayley,helix=helix,samples=samples)

if __name__ == '__main__':
    result_chiral_r01=chiral_r01()
    print(json.dumps({k:v for k,v in result_chiral_r01.items() if k!='samples'},indent=2))
    print('SAMPLES_JSON='+json.dumps(result_chiral_r01['samples']))
