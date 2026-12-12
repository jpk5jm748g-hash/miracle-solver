"""Public benchmark: Cs+ spinor 1e-X2C HF, gamma5 and dipole picture change,
and self-consistent weak-field orbital response. Nonrelativistic two-electron
Coulomb/exchange in X2C picture; not a correlated neutral-atom APV prediction."""
import json,sys
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import svd,eigh
import scipy,pyscf
from pyscf import gto,lib
from pyscf.x2c import x2c
lib.num_threads(2)
c=lib.param.LIGHT_SPEED
GF=2.2225161464300974e-14; QW=-73.23
R=4.8/52917.7210903; sigma=R/np.sqrt(3)
mode=int(sys.argv[1])
basis=gto.basis.load("ano-rcc@7s6p4d","Cs")
basis += [[l,[ex,1.0]] for l in [0,1] for ex in [0.002,0.006,0.018]]
if mode:
    basis += [[l,[ex,1.0]] for l in [0,1] for ex in [2e5,2e7,2e9]]
mol=gto.M(atom="Cs 0 0 0",unit="Bohr",basis={"Cs":basis},charge=1,spin=0,nucmod="G",verbose=3,max_memory=3000)
mol.set_nuc_mod(0,3/(2*R*R))
mf=x2c.UHF(mol)
mf.with_x2c.xuncontract=True
mf.conv_tol=1e-11;mf.conv_tol_grad=1e-7;mf.max_cycle=80
h0=mf.get_hcore();S=mf.get_ovlp()
mf.get_hcore=lambda *a,**kw:h0
E=mf.kernel();assert mf.converged
C=mf.mo_coeff; eps=mf.mo_energy;dm=mf.make_rdm1()
n=mol.nao_2c();occ=np.arange(54);vir=np.arange(54,n)
loc=mol.ao_loc_2c()
si=np.concatenate([np.arange(loc[i],loc[i+1]) for i in range(mol.nbas) if mol.bas_angular(i)==0])
X=C[si,:]; sw=np.einsum("ij,ik,kj->j",X.conj(),S[np.ix_(si,si)],X).real
ss=vir[sw[vir]>.9]; A=ss[:2];B=ss[2:4];assert len(B)==2 and eps[B[1]]<0
assert abs(eps[A[0]]-eps[A[1]])<1e-6 and abs(eps[B[0]]-eps[B[1]])<1e-6
print("BOUND",eps[A],eps[B],"ao",n,flush=True)
helper=mf.with_x2c
xmol=helper.get_xmol()[0]
print('X2C_UNCONTRACTED',xmol.nao_2c(),flush=True)
def odd(nr):
    u,w=roots_legendre(nr);t=6*(u+1); wt=6*w
    mu,wm=roots_legendre(8);phi=np.arange(16)*2*np.pi/16
    dirs=np.array([[np.sqrt(1-m*m)*np.cos(p),np.sqrt(1-m*m)*np.sin(p),m] for m in mu for p in phi])
    wa=np.repeat(wm,16)*2*np.pi/16
    xyz=(sigma*t[:,None,None]*dirs[None,:,:]).reshape(-1,3)
    wg=((wt*t*t*np.exp(-t*t/2)/(2*np.pi)**1.5)[:,None]*wa).ravel()
    out=np.zeros((xmol.nao_2c(),xmol.nao_2c()),complex)
    for j in range(0,len(xyz),512):
        L=xmol.eval_gto("GTOval_spinor",xyz[j:j+512]); Q=xmol.eval_gto("GTOval_sp_spinor",xyz[j:j+512])/(2*c)
        out+=np.einsum("sgi,g,sgj->ij",L.conj(),wg[j:j+512],Q,optimize=True)
    return out*GF*QW/(2*np.sqrt(2))
helper=mf.with_x2c
W=helper.picture_change(odd_operator=odd(128))
W32=helper.picture_change(odd_operator=odd(64))
D=helper.picture_change(even_operator=("int1e_r_spinor","int1e_sprsp_spinor"))[2]
W=(W+W.conj().T)/2;D=(D+D.conj().T)/2
wm=C.conj().T@W@C;d=C.conj().T@D@C
def resp(w,idx):
    T=np.zeros((2,2),complex)
    for i,b in enumerate(B):
        for j,a in enumerate(A):
            ia=np.setdiff1d(idx,A);ib=np.setdiff1d(idx,B)
            T[i,j]=np.sum(d[b,ia]*w[ia,a]/(eps[a]-eps[ia]))+np.sum(w[b,ib]*d[ib,a]/(eps[b]-eps[ib]))
    return T
norm=lambda t:float(np.linalg.norm(t)/np.sqrt(2))
bare=resp(wm,vir); allbare=resp(wm,np.arange(n))
# Linearized self-consistent weak response. Use normalized field in MO metric,
# so the response amplitude is numerically well-scaled.
scale=np.linalg.norm(wm,2)
u=wm/scale
den=eps[occ][None,:]-eps[vir][:,None]
def delta_dm(v):
    Z=v[np.ix_(vir,occ)]/den
    dmo=np.zeros((n,n),complex);dmo[np.ix_(vir,occ)]=Z;dmo[np.ix_(occ,vir)]=Z.conj().T
    return C@dmo@C.conj().T
def induced(v):
    j,k=mf.get_jk(dm=delta_dm(v),hermi=1)
    return C.conj().T@(j-k)@C
# Solve real-linear response on occupied/virtual block via damped DIIS.
# scipy GMRES on real+imaginary parts; use batched J/K only through public SCF interface.
from scipy.sparse.linalg import gmres,LinearOperator
shape=(len(vir),len(occ));size=np.prod(shape)
def pack(z):return np.r_[z.real.ravel(),z.imag.ravel()]
def unpack(z):return (z[:size]+1j*z[size:]).reshape(shape)
def field(z):
    v=np.zeros((n,n),complex);v[np.ix_(vir,occ)]=z;v[np.ix_(occ,vir)]=z.conj().T
    return v
def mat(z):
    v=induced(field(unpack(z)))
    return z-pack(v[np.ix_(vir,occ)])
rhs=pack(u[np.ix_(vir,occ)])
count=[0]
def cb(v):
    count[0]+=1
    if count[0]%5==0: print("GMRES",count[0],float(v),flush=True)
sol,info=gmres(LinearOperator((2*size,2*size),matvec=mat,dtype=float),rhs,rtol=2e-9,atol=1e-13,restart=18,maxiter=3,callback=cb,callback_type="pr_norm")
rel=np.linalg.norm(mat(sol)-rhs)/np.linalg.norm(rhs)
wrel=wm+scale*induced(field(unpack(sol)))
T=resp(wrel,np.arange(n)); Tv=resp(wrel,vir)
out=dict(mode=mode,xmol_spinor=xmol.nao_2c(),nao_spinor=n,electrons=mol.nelectron,core_Eh=float(E),s6=eps[A].tolist(),s7=eps[B].tolist(),weak_norm_Eh=float(scale),weak_64_128_rel=float(np.linalg.norm(W-W32)/np.linalg.norm(W)),weak_parity_ss=float(np.max(abs(wm[np.ix_(np.r_[A,B],np.r_[A,B])]))),D_ss=float(np.max(abs(d[np.ix_(A,B)]))),metric_error=float(np.max(abs(C.conj().T@S@C-np.eye(n)))),bare_virtual_ea0=norm(bare),bare_all_ea0=norm(allbare),relaxed_all_ea0=norm(T),relaxed_virtual_ea0=norm(Tv),response_change_norm_ea0=norm(T-allbare),gmres_info=int(info),gmres_iterations=count[0],gmres_relres=float(rel),python=sys.version,pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__)
print("RESULT",json.dumps(out),flush=True)
open("cs-x2c-uncontracted.json","w").write(json.dumps(out,indent=2))
assert info==0 and rel<1e-7
