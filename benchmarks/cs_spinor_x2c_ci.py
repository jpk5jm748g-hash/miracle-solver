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
mf.with_x2c.xuncontract=False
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
def odd(nr):
    u,w=roots_legendre(nr);t=6*(u+1); wt=6*w
    mu,wm=roots_legendre(8);phi=np.arange(16)*2*np.pi/16
    dirs=np.array([[np.sqrt(1-m*m)*np.cos(p),np.sqrt(1-m*m)*np.sin(p),m] for m in mu for p in phi])
    wa=np.repeat(wm,16)*2*np.pi/16
    xyz=(sigma*t[:,None,None]*dirs[None,:,:]).reshape(-1,3)
    wg=((wt*t*t*np.exp(-t*t/2)/(2*np.pi)**1.5)[:,None]*wa).ravel()
    L=mol.eval_gto("GTOval_spinor",xyz); Q=mol.eval_gto("GTOval_sp_spinor",xyz)/(2*c)
    return np.einsum("sgi,g,sgj->ij",L.conj(),wg,Q,optimize=True)*GF*QW/(2*np.sqrt(2))
helper=mf.with_x2c
W=helper.picture_change(odd_operator=odd(64))
W32=helper.picture_change(odd_operator=odd(32))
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

# Active-space CI in the same approximate 2c Hamiltonian, 3 active electrons.
from pyscf import ao2mo
from itertools import combinations
# Select occupied p1/2 doublet using basis kappa inferred from j-adapted spinor shells.
# p1/2 weight determined directly via eigenspace of angular projector.
# PySCF spinor order per p contraction: j=l-1/2 (2), then j=l+1/2 (4).
pi=np.concatenate([np.arange(loc[i],loc[i+1]) for i in range(mol.nbas) if mol.bas_angular(i)==1])
xp=C[pi,:];pw=np.einsum("ij,ik,kj->j",xp.conj(),S[np.ix_(pi,pi)],xp).real
# All p-like states clustered by energy. Highest occupied p doublet of size two.
def clusters(ix):
    ans=[]
    for i in ix:
        if not ans or abs(eps[i]-eps[ans[-1][0]])>1e-6: ans.append([int(i)])
        else: ans[-1].append(int(i))
    return ans
ocp=clusters(occ[pw[occ]>.9]);vp=clusters(vir[pw[vir]>.9])
pc=[z for z in ocp if len(z)==2][-1]
pv=[z for z in vp if len(z)==2]
assert len(pv)>=2
# two s doublets + two p1/2 doublets + occupied 5p1/2 doublet,
# optionally include two lowest p3/2 quartets in second case.
active=np.array(sorted(pc+list(A)+list(B)+pv[0]+pv[1]+([i for z in [q for q in vp if len(q)==4][:1] for i in z] if mode else [])))
nact=len(active); Eps=eps[active]; V=C[:,active]
coreact=[int(np.where(active==i)[0][0]) for i in pc]
print("ACTIVE",active.tolist(),Eps.tolist(),"core",coreact,flush=True)
g=ao2mo.full(mol,V,intor="int2e_spinor",aosym="s4",max_memory=2000).reshape((nact,)*4)
# Verify transformed integral with the physical J-K expectation of active reference pair.
v0=V[:,coreact]; J,K=mf.get_jk(dm=v0@v0.conj().T,hermi=1)
jk=V.conj().T@(J-K)@V
contract=sum(g[:,:,i,i]-g[:,i,i,:] for i in coreact)
erierr=float(np.max(abs(jk-contract)))
assert erierr<2e-7,erierr
h=np.diag(Eps)-contract; W1=wm[np.ix_(active,active)];D1=d[np.ix_(active,active)]
bits=[sum(1<<j for j in ix) for ix in combinations(range(nact),3)]; lookup={v:i for i,v in enumerate(bits)}
N=len(bits);HH=np.zeros((N,N),complex);WW=HH.copy();DD=HH.copy()
pairs=list(combinations(range(nact),2))
def ann(b,i):
    return (b^(1<<i),(-1)**((b&((1<<i)-1)).bit_count())) if b&(1<<i) else (b,0)
def cre(b,i):
    return (b^(1<<i),(-1)**((b&((1<<i)-1)).bit_count())) if not b&(1<<i) else (b,0)
for col,b in enumerate(bits):
    for j in range(nact):
        u,a=ann(b,j)
        if not a:continue
        for i in range(nact):
            v,s=cre(u,i)
            if s:
                row=lookup[v];HH[row,col]+=a*s*h[i,j];WW[row,col]+=a*s*W1[i,j];DD[row,col]+=a*s*D1[i,j]
    for k,l in pairs:
        u,a=ann(b,k);u,bsgn=ann(u,l)
        if not a*bsgn:continue
        for i,j in pairs:
            v,s=cre(u,j);v,t=cre(v,i)
            if s*t:HH[lookup[v],col]+=a*bsgn*s*t*(g[i,k,j,l]-g[i,l,j,k])
herm=float(np.max(abs(HH-HH.conj().T))); assert herm<1e-7
parity=np.array([(-1)**sum(pw[active[i]]>.9 for i in range(nact) if b&(1<<i)) for b in bits])
ev=np.where(parity==1)[0];od=np.where(parity==-1)[0]
assert np.max(abs(HH[np.ix_(ev,od)]))<1e-7
assert max(np.max(abs(WW[np.ix_(ev,ev)])),np.max(abs(WW[np.ix_(od,od)])))<1e-12
e,U=eigh(HH[np.ix_(ev,ev)]);f,VV=eigh(HH[np.ix_(od,od)])
Woe=VV.conj().T@WW[np.ix_(od,ev)]@U;Doe=VV.conj().T@DD[np.ix_(od,ev)]@U
# verify labels via reference 5p pair plus valence overlaps
def ref_weight(ids):
    ix=[lookup[(1<<coreact[0])+(1<<coreact[1])+(1<<int(np.where(active==j)[0][0]))] for j in ids]
    return np.sum(abs(U[np.searchsorted(ev,ix),:])**2,axis=0)
aw=ref_weight(A);bw=ref_weight(B)
a=np.argsort(aw)[-2:];b=np.argsort(bw)[-2:];assert not set(a)&set(b)
assert min(aw[a])>.5 and min(bw[b])>.5
T=np.zeros((2,2),complex)
for i,j in enumerate(b):
    for k,l in enumerate(a):
        T[i,k]=np.sum(Doe[:,j].conj()*Woe[:,l]/(e[l]-f)+Woe[:,j].conj()*Doe[:,l]/(e[j]-f))
out=dict(mode=mode,nact=nact,determinants=N,even=len(ev),odd=len(od),eri_JK_maxerr=erierr,herm_err=herm,active_orbitals=active.tolist(),target6=e[a].tolist(),target7=e[b].tolist(),ref6=aw[a].tolist(),ref7=bw[b].tolist(),gap_min=float(min(np.min(abs(e[a,None]-f)),np.min(abs(e[b,None]-f)))),ci_apv_ea0=norm(T),bare_allvirtual_ea0=norm(bare),python=sys.version,pyscf=pyscf.__version__)
print("RESULT",json.dumps(out),flush=True);open("cs-x2c-ci.json","w").write(json.dumps(out,indent=2))
