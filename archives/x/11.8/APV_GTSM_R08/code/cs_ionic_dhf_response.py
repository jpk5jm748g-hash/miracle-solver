"""Generic public Cs+ Dirac-Coulomb frozen-core valence response benchmark.
Not a neutral-atom correlated APV prediction. No unpublished inputs."""
import os,json,sys
import numpy as np
from scipy.special import roots_legendre
from pyscf import gto,scf,lib
import pyscf,scipy
lib.num_threads(2)
c=lib.param.LIGHT_SPEED
GF=2.2225161464300974e-14
R=4.8/52917.7210903
sig=R/np.sqrt(3)
qw=-73.23
def weak(mol,nr):
    u,w=roots_legendre(nr); t=6*(u+1); wt=6*w
    mu,wm=roots_legendre(8); phi=np.arange(16)*2*np.pi/16
    dirs=np.array([[np.sqrt(1-m*m)*np.cos(p),np.sqrt(1-m*m)*np.sin(p),m] for m in mu for p in phi])
    wa=np.repeat(wm,16)*2*np.pi/16
    xyz=(sig*t[:,None,None]*dirs[None,:,:]).reshape(-1,3)
    weight=(wt*t*t*np.exp(-t*t/2)/(2*np.pi)**1.5)[:,None]*wa[None,:]
    n=mol.nao_2c(); L=mol.eval_gto("GTOval_spinor",xyz)
    S=mol.eval_gto("GTOval_sp_spinor",xyz)/(2*c)
    LS=np.einsum("sgi,g,sgj->ij",L.conj(),weight.ravel(),S,optimize=True)
    W=np.zeros((2*n,2*n),complex); W[:n,n:]=LS; W[n:,:n]=LS.conj().T
    return W*(GF*qw/(2*np.sqrt(2)))
def run(spec,extra):
    basis=gto.basis.load(spec,"Cs")
    if extra:
        basis=basis+[[l,[ex,1.0]] for l in [0,1] for ex in [0.004,0.012,2e5,2e6,2e7,2e8]]
    # Gaussian charge model same illustrative rms radius as weak density.
    mol=gto.M(atom="Cs 0 0 0",unit="Bohr",basis={"Cs":basis},charge=1,spin=0,nucmod="G",verbose=3,max_memory=4000)
    mol.set_nuc_mod(0,3/(2*R*R))
    mf=scf.DHF(mol); mf.conv_tol=1e-9; mf.max_cycle=80
    E=mf.kernel()
    if not mf.converged: raise RuntimeError("DHF SCF failed")
    n=mol.nao_2c(); C=mf.mo_coeff; eps=mf.mo_energy; S=mf.get_ovlp()
    # classify s1/2 virtuals by large-component s-shell metric weight
    loc=mol.ao_loc_2c(); idx=np.concatenate([np.arange(loc[i],loc[i+1]) for i in range(mol.nbas) if mol.bas_angular(i)==0])
    X=C[idx,:]; sw=np.einsum("ij,ik,kj->j",X.conj(),S[np.ix_(idx,idx)],X).real
    vir=np.where((mf.mo_occ==0)&(np.arange(len(eps))>=n))[0]
    ss=vir[sw[vir]>.5]; print("s_virtuals",[(int(i),float(eps[i]),float(sw[i])) for i in ss[:8]],flush=True)
    if len(ss)<4: raise RuntimeError("Need two s doublets")
    A=ss[:2]; B=ss[2:4]
    assert abs(eps[A[0]]-eps[A[1]])<1e-5 and abs(eps[B[0]]-eps[B[1]])<1e-5
    with mol.with_common_orig((0,0,0)):
        dl=mol.intor_symmetric("int1e_r_spinor",comp=3)[2]
        ds=mol.intor_symmetric("int1e_sprsp_spinor",comp=3)[2]/(2*c)**2
    D=np.zeros_like(S);D[:n,:n]=dl;D[n:,n:]=ds
    D=C.conj().T@D@C
    def calc(nr):
        W=C.conj().T@weak(mol,nr)@C
        V=np.setdiff1d(vir,np.r_[A,B])
        T=np.zeros((2,2),complex)
        for i,b in enumerate(B):
            for j,a in enumerate(A):
                T[i,j]=np.sum(D[b,V]*W[V,a]/(eps[a]-eps[V])+W[b,V]*D[V,a]/(eps[b]-eps[V]))
        return float(np.linalg.norm(T)/np.sqrt(2)),float(np.max(abs(W-W.conj().T))),float(np.max(abs(W[np.ix_(A,B)]))),[float(v) for v in np.linalg.svd(T,compute_uv=False)]
    x=calc(32);y=calc(64)
    return dict(spec=spec,extra=extra,energy_Eh=E,nao_2c=n,nelectron=mol.nelectron,eps_6s=eps[A].tolist(),eps_7s=eps[B].tolist(),s_weights=sw[np.r_[A,B]].tolist(),amp32=x[0],amp64=y[0],W_hermiticity=y[1],W_ss=y[2],singular_values=y[3],S_metric_error=float(np.max(abs(C.conj().T@S@C-np.eye(2*n)))),coefficient=float(y[0]/(abs(qw)/78*1e-11)),nuclear_rms_fm=4.8)
out={"python":sys.version,"numpy":np.__version__,"scipy":scipy.__version__,"pyscf":pyscf.__version__,"runs":[]}
for spec,extra in [("ano-rcc@7s6p4d1f",False),("ano-rcc@7s6p4d1f",True)]:
    try:
        res=run(spec,extra);out["runs"].append(res); print("RESULT",json.dumps(res),flush=True)
    except Exception as e:
        import traceback;traceback.print_exc();out["runs"].append({"spec":spec,"extra":extra,"error":str(e)})
    open("cs-dhf.json","w").write(json.dumps(out,indent=2))
if not any("amp64" in r for r in out["runs"]): raise RuntimeError("All benchmark cases failed")
print(json.dumps(out,indent=2))
