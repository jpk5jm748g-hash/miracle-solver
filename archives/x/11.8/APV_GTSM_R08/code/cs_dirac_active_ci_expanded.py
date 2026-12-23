"""Standard finite-active-space Dirac-Coulomb benchmark for neutral Cs.
Public atomic constants; no experimental or private data. Not an RCCSDT calculation."""
import itertools, json, sys
import numpy as np
from scipy.special import roots_legendre
from pyscf import gto, scf, ao2mo, lib
import pyscf, scipy
lib.num_threads(4)
c=lib.param.LIGHT_SPEED
R=4.8/52917.7210903
GF=2.2225161464300974e-14
spec=sys.argv[1] if len(sys.argv)>1 else 'ano-rcc@6s5p3d1f'
np_groups=int(sys.argv[2]) if len(sys.argv)>2 else 4
out=dict(p_groups_requested=np_groups,basis=spec,pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__,python=sys.version)
def save():
    open('cs-dirac-ci.json','w').write(json.dumps(out,indent=2))
    print('RESULT',json.dumps(out),flush=True)
basis=gto.basis.load(spec,'Cs')+[[l,[e,1.0]] for l in (0,1) for e in (.002,.006,.018)]
mol=gto.M(atom='Cs 0 0 0',unit='Bohr',basis={'Cs':basis},charge=1,spin=0,nucmod='G',verbose=4,max_memory=3000)
mol.set_nuc_mod(0,3/(2*R*R))
mf=scf.DHF(mol); mf.conv_tol=1e-9; mf.max_cycle=80
E=mf.kernel()
if not mf.converged: raise RuntimeError('DHF failed')
n=mol.nao_2c(); C=mf.mo_coeff; eps=mf.mo_energy; S=mf.get_ovlp(); loc=mol.ao_loc_2c()
def weights(l):
    ix=np.concatenate([np.arange(loc[k],loc[k+1]) for k in range(mol.nbas) if mol.bas_angular(k)==l])
    X=C[ix,:]; return np.einsum('ij,ik,kj->j',X.conj(),S[np.ix_(ix,ix)],X).real
sw,pw=weights(0),weights(1)
def groups(ix):
    result=[]
    for i in ix:
        if not result or abs(eps[i]-eps[result[-1][0]])>1e-6: result.append([])
        result[-1].append(int(i))
    return result
occ=np.flatnonzero(mf.mo_occ>0)
vir=np.flatnonzero((mf.mo_occ==0)&(np.arange(len(eps))>=n))
core=[g for g in groups(occ[pw[occ]>.5]) if len(g)==2][-1]
ss=groups(vir[sw[vir]>.5])[:2]; pp=groups(vir[pw[vir]>.5])[:np_groups]
assert len(ss)==2 and len(pp)==np_groups and all(len(g)==2 for g in ss) and all(len(g) in (2,4) for g in pp)
active=core+sum(ss,[])+sum(pp,[])
assert len(set(active))==len(active)
out.update(DHF_Eh=float(E),nao_2c=n,core=core,s_groups=ss,p_groups=pp,orbital_energies_Eh=eps[active].tolist(),metric_error=float(np.max(abs(C.conj().T@S@C-np.eye(2*n)))))
save()
frozen=np.setdiff1d(occ,core)
U=C[:,active]; L=U[:n]; T=U[n:]/(2*c)
dm=C[:,frozen]@C[:,frozen].conj().T
vj,vk=mf.get_jk(mol,dm)
h=U.conj().T@(mf.get_hcore()+vj-vk)@U
m=len(active)
def tr(a,b,op):
    return ao2mo.general(mol,(a,a,b,b),intor=op,aosym='s4').reshape(m,m,m,m)
eri=tr(L,L,'int2e_spinor')+tr(T,T,'int2e_spsp1spsp2_spinor')
ls=tr(L,T,'int2e_spsp2_spinor')
eri+=ls+ls.transpose(2,3,0,1)
np.savez_compressed('active_integrals.npz',h=h,eri=eri,eps=eps[active],active=active)
out.update(eri_exchange_error=float(np.max(abs(eri-eri.transpose(2,3,0,1)))),eri_hermiticity=float(np.max(abs(eri-eri.transpose(1,0,3,2).conj()))))
D=np.zeros((2*n,2*n),complex)
D[:n,:n]=mol.intor_symmetric('int1e_r_spinor',comp=3)[2]
D[n:,n:]=mol.intor_symmetric('int1e_sprsp_spinor',comp=3)[2]/(2*c)**2
D=U.conj().T@D@U
def weak(nr):
    u,w=roots_legendre(nr); t=6*(u+1); wt=6*w
    mu,wm=roots_legendre(8); phi=np.arange(16)*2*np.pi/16
    dirs=np.array([[np.sqrt(1-a*a)*np.cos(p),np.sqrt(1-a*a)*np.sin(p),a] for a in mu for p in phi])
    xyz=(R/np.sqrt(3)*t[:,None,None]*dirs[None,:,:]).reshape(-1,3)
    weight=((wt*t*t*np.exp(-t*t/2)/(2*np.pi)**1.5)[:,None]*(np.repeat(wm,16)*2*np.pi/16)[None,:]).ravel()
    l=mol.eval_gto('GTOval_spinor',xyz)@L
    s=mol.eval_gto('GTOval_sp_spinor',xyz)@T
    ls=np.einsum('sgi,g,sgj->ij',l.conj(),weight,s,optimize=True)
    return (ls+ls.conj().T)*GF*(-73.23)/(2*np.sqrt(2))
W=weak(64); W32=weak(32); W96=weak(96)
np.savez_compressed('active_operators.npz',D=D,W=W,W32=W32,W96=W96)
dets=[sum(1<<p for p in g) for g in itertools.combinations(range(m),3)]
idx={v:i for i,v in enumerate(dets)}
def op(x,p,create):
    bit=1<<p
    if bool(x&bit)==create: return None
    return (x^bit,(-1)**((x&(bit-1)).bit_count()))
def one(a):
    M=np.zeros((len(dets),len(dets)),complex)
    for j,x in enumerate(dets):
        for q in range(m):
            v=op(x,q,False)
            if v is None: continue
            for p in range(m):
                w=op(v[0],p,True)
                if w is not None: M[idx[w[0]],j]+=a[p,q]*v[1]*w[1]
    return M
H=one(h)
for j,x in enumerate(dets):
    for q in range(m):
        v=op(x,q,False)
        if v is None: continue
        for s in range(m):
            w=op(v[0],s,False)
            if w is None: continue
            for r in range(m):
                u=op(w[0],r,True)
                if u is None: continue
                for p in range(m):
                    t=op(u[0],p,True)
                    if t is not None: H[idx[t[0]],j]+=.5*eri[p,q,r,s]*v[1]*w[1]*u[1]*t[1]
DM=one(D); WM=one(W); W32M=one(W32); W96M=one(W96)
# CI parity from complete s/p spinor multiplets.
par=np.array([(-1)**sum((x>>k)&1 for k,i in enumerate(active) if pw[i]>.5) for x in dets])
ev=np.flatnonzero(par==1); od=np.flatnonzero(par==-1)
def maxabs(x): return float(np.max(abs(x)))
out.update(determinants=len(dets),even=len(ev),odd=len(od),H_hermiticity=maxabs(H-H.conj().T),H_parity=maxabs(H[np.ix_(ev,od)]),D_even=maxabs(DM[np.ix_(ev,ev)]),W_even=maxabs(WM[np.ix_(ev,ev)]),W_quadrature_diff=maxabs(WM-W32M),W_quadrature_diff_96=maxabs(WM-W96M))
np.savez_compressed('ci_matrices.npz',H=H,D=DM,W=WM,parity=par,dets=dets)
assert out['H_hermiticity']<1e-8 and out['H_parity']<1e-8
assert out['D_even']<1e-8 and out['W_even']<1e-16
he=H[np.ix_(ev,ev)]; ho=H[np.ix_(od,od)]
ee,ve=np.linalg.eigh((he+he.conj().T)/2); eo,vo=np.linalg.eigh((ho+ho.conj().T)/2)
def roots(g):
    seed=[idx[(1<<0)|(1<<1)|(1<<active.index(i))] for i in g]
    loc=[int(np.flatnonzero(ev==i)[0]) for i in seed]
    score=np.sum(abs(ve[loc,:])**2,axis=0)
    k=np.argsort(score)[-2:]
    return np.sort(k),score[k].tolist()
a,wa=roots(ss[0]); b,wb=roots(ss[1])
assert not set(a)&set(b)
np.savez_compressed('ci_eigenpairs.npz',ee=ee,eo=eo,ve=ve,vo=vo,even=ev,odd=od,target_a=a,target_b=b)
out.update(target_a=ee[a].tolist(),target_b=ee[b].tolist(),target_a_weights=wa,target_b_weights=wb,even_residual=maxabs(he@ve-ve*ee),odd_residual=maxabs(ho@vo-vo*eo))
d=ve.conj().T@DM[np.ix_(ev,od)]@vo
def response(w):
    w=vo.conj().T@w[np.ix_(od,ev)]@ve
    amp=np.array([[np.sum(d[i,:]*w[:,j]/(ee[j]-eo)+w[:,i].conj()*d[j,:].conj()/(ee[i]-eo)) for j in a] for i in b])
    return np.linalg.svd(amp,compute_uv=False).tolist()
out.update(gap_a=float(np.min(abs(ee[a,None]-eo))),gap_b=float(np.min(abs(ee[b,None]-eo))),target_excitation_Eh=float(np.mean(ee[b])-np.mean(ee[a])),amplitude_singular_values_au=response(WM),amplitude32_singular_values_au=response(W32M),amplitude96_singular_values_au=response(W96M))
save()
