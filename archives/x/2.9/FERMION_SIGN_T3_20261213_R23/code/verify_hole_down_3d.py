#!/usr/bin/env python3
"""Independent CAR and positive transfer validation for finite-density hole/down Hubbard.
Only numpy/scipy; reproducible fixed-seed tests. All canonical fermion signs are
computed independently of the particle-hole formula by Jordan-Wigner bit parity.
"""
import json, math, argparse
from pathlib import Path
import numpy as np
from scipy.linalg import expm, eigvalsh


def lattice(dims, hopping=0.71):
    dims=tuple(map(int,dims)); d=len(dims)
    pts=list(np.ndindex(*dims)); n=len(pts); index={p:i for i,p in enumerate(pts)}
    Ku=np.zeros((n,n),dtype=float); Kd=np.zeros((n,n),dtype=float)
    # Site-specific kinetic offsets and local attraction (nonconstant).
    for i,p in enumerate(pts):
        Ku[i,i]=0.14*np.cos(0.4+i*0.37)
        Kd[i,i]=0.11*np.sin(0.2+i*0.29)
    U=0.53+0.19*np.cos(np.arange(n)*0.47)
    for i,p in enumerate(pts):
        for a,L in enumerate(dims):
            nbr=list(p); nbr[a]=(nbr[a]+1)%L; j=index[tuple(nbr)]
            seam=(p[a]==L-1)
            # hole compensating Z2 up holonomy = (-1)^L, down trivial.
            qu=(-1 if L%2 else 1) if seam else 1
            t=hopping*(1+0.07*np.sin(i*0.9+a))
            # For L=2, parallel lattice bonds sum on same pair as they should.
            Ku[i,j]+=-t*qu; Ku[j,i]+=-t*qu
            Kd[i,j]+=-t; Kd[j,i]+=-t
    eta=np.array([(-1)**sum(p) for p in pts])
    Kh=-Ku.T * np.outer(eta,eta)
    return pts,Ku,Kd,Kh,U,eta


def fock_matrix(pts,Ku,Kd,U):
    n=len(pts); states=[]
    for hole in range(n):
        for down in range(n):
            mask=(((1<<n)-1) ^ (1<<hole)) | (1<<(n+down))
            states.append(mask)
    index={v:i for i,v in enumerate(states)}; dim=n*n
    H=np.zeros((dim,dim),dtype=float)
    def annihilate(mask,site):
        if not ((mask>>site)&1): return None
        return (mask^(1<<site), (-1)**((mask&((1<<site)-1)).bit_count()))
    def create(mask,site):
        if (mask>>site)&1: return None
        return (mask|(1<<site), (-1)**((mask&((1<<site)-1)).bit_count()))
    for j,mask in enumerate(states):
        for sigma,K in enumerate((Ku,Kd)):
            for x in range(n):
                for y in range(n):
                    if K[x,y]==0: continue
                    ann=annihilate(mask,sigma*n+y)
                    if ann is None: continue
                    cr=create(ann[0],sigma*n+x)
                    if cr is None: continue
                    i=index.get(cr[0]); assert i is not None
                    H[i,j]+=K[x,y]*ann[1]*cr[1]
        diagonal=0.
        for x in range(n):
            nu=(mask>>x)&1; nd=(mask>>(n+x))&1
            diagonal-=U[x]*(nu-0.5)*(nd-0.5)
        H[j,j]+=diagonal
    return H


def reduced_matrix(pts,Ku,Kd,Kh,U):
    n=len(pts)
    # V is the exact local Hubbard interaction after particle-hole.
    V=np.array([np.sum(U/4)-0.5*(U[a]+U[b])+(U[a] if a==b else 0)
       for a in range(n) for b in range(n)])
    H=np.kron(Kh,np.eye(n))+np.kron(np.eye(n),Kd)+np.diag(V)+np.trace(Ku)*np.eye(n*n)
    return H,V


def positive_transfer(Kh,Kd,V,beta,M):
    dt=beta/M
    Eh=expm(-dt*Kh); Ed=expm(-dt*Kd)
    P=np.kron(Eh,Ed)
    T=P*np.exp(-dt*V)[None,:]
    return T,Eh,Ed


def bridge_sample(T,M,rng):
    # Columns are old state, rows are next state; T^M diagonal gives q0 law.
    d=T.shape[0]; powers=[np.eye(d)]
    for _ in range(M): powers.append(powers[-1]@T)
    p=np.maximum(0,np.diag(powers[M]));p=p/p.sum()
    q0=int(rng.choice(d,p=p)); path=[q0]; cur=q0
    for m in range(M-1,0,-1):
        weights=np.maximum(T[:,cur]*powers[m-1][q0,:],0)
        weights=weights/weights.sum()
        cur=int(rng.choice(d,p=weights));path.append(cur)
    return path,p


def run(output):
    rng=np.random.default_rng(2601117)
    cases={}
    for dims in [(3,), (3,3), (3,3,3)]:
        pts,Ku,Kd,Kh,U,eta=lattice(dims)
        n=len(pts); Hred,V=reduced_matrix(pts,Ku,Kd,Kh,U)
        assert np.all(np.linalg.eigvalsh(Kh).imag==0)
        offh=Kh-np.diag(np.diag(Kh));offd=Kd-np.diag(np.diag(Kd))
        assert offh.max()<=1e-12 and offd.max()<=1e-12, (dims,offh.max(),offd.max())
        # On actual physical Fock states, the required local basis transform
        # is phase (-1)^hole * staggered eta[hole].
        Hf=fock_matrix(pts,Ku,Kd,U)
        phases=np.array([(-1)**a *eta[a] for a in range(n) for b in range(n)])
        Hg=Hf*np.outer(phases,phases)
        err=float(np.max(np.abs(Hg-Hred)))
        assert err<2e-11,(dims,err)
        Hkin=np.kron(Kh,np.eye(n))+np.kron(np.eye(n),Kd)
        commutator_fro=float(np.linalg.norm(Hkin*(V[None,:]-V[:,None])))
        assert commutator_fro>1e-8
        data={"n_sites":n,"n_physical_particles":n,"local_interaction_kinetic_commutator_Frobenius":commutator_fro,"positive_offdiag_max_hole":float(offh.max()),
              "positive_offdiag_max_down":float(offd.max()),"CAR_operator_max_error":err,
              "Z2_up_noncontractible":[(-1 if L%2 else 1) for L in dims],
              "Z2_down_noncontractible":[1 for L in dims]}
        if n<=9:
            beta=0.83
            exact=float(np.exp(-beta*eigvalsh(Hred)).sum())
            ztests={}
            for M in (1,2,4,8):
                T,Eh,Ed=positive_transfer(Kh,Kd,V,beta,M)
                assert np.min(Eh)>=-1e-13 and np.min(Ed)>=-1e-13
                z=float(np.exp(-beta*np.trace(Ku))*np.trace(np.linalg.matrix_power(T,M)))
                ztests[str(M)]={"Z_M":z,"relative_trotter_error":abs(z-exact)/exact,
                          "transfer_min_entry":float(T.min())}
            data["exact_Z"]=exact;data["Trotter_tests"]=ztests
            if n==3:
                T,_,_=positive_transfer(Kh,Kd,V,beta,4)
                d=T.shape[0]; count=12000; frequency=np.zeros(d)
                phi_residual=[]
                for s in range(count):
                    path,p=bridge_sample(T,4,rng)
                    frequency[path[0]]+=1
                    a,b=divmod(path[0],n)
                    mean=np.sqrt(beta*U/4)*(np.eye(n)[b]-np.eye(n)[a])
                    phi=rng.standard_normal(n)+mean
                    phi_residual.append(float(phi.mean()-mean.mean()))
                data["worldline_sampler"]={"samples":count,
                    "q0_empirical_TV":float(np.abs(frequency/count-p).sum()/2),
                    "phi_centered_empirical_mean":float(np.mean(phi_residual))}
        cases['x'.join(map(str,dims))]=data
        print(dims, 'CAR err',err,'n',n,flush=True)
    # Check a local Gaussian Hubbard identity independently for four onsite occupations
    u,dt=0.71,0.12;g=np.sqrt(dt*u); local={}
    from numpy.polynomial.hermite import hermgauss
    ghx,ghw=hermgauss(22)
    for a in (0,1):
        for b in (0,1):
            lhs=np.exp(dt*u*(a-0.5)*(b-0.5))
            rhs=np.exp(-dt*u/4)*np.dot(ghw/np.sqrt(np.pi),np.exp(g*np.sqrt(2)*ghx*(a+b-1)))
            local[str((a,b))]=float(abs(lhs-rhs))
    cases['onsite_Gaussian_identity_max_error']=max(local.values())
    assert cases['onsite_Gaussian_identity_max_error']<1e-12
    output=Path(output); output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(cases,ensure_ascii=False,indent=2)+'\n')
    print('Saved',output)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--output',default='results/hole_down_3d_verification.json'); args=ap.parse_args()
    run(args.output)
