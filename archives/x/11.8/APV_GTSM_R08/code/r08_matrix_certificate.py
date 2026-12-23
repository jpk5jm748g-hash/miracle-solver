"""Independent NumPy post-processing of original R07 PySCF matrix artifacts.
All certificate inequalities use exact integer/fraction arithmetic for the stored
binary64 matrices; floating eigensolvers supply candidates only. No physical
integral generation or additional specialist solver is performed here.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json, hashlib, zipfile, time, sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'verification/github_r08'
Q=2**44; L=2**22; SCALE=2**40
# Quantized complex matrices, separate real/imaginary signed integers.
def qi(x):
    x=np.asarray(x); assert np.all(np.isfinite(x)); assert np.max(abs(x))<2**8
    return (np.rint(x.real*Q).astype(np.int64),np.rint(x.imag*Q).astype(np.int64))
def adj(a):return (a[0].T,-a[1].T)
def norm_int(a,den):
    # Exact sqrt upper bound with one unit of integer numerator precision.
    s=sum(int(v)**2 for ar in a for v in ar.flat)
    k=isqrt(s);return F(k+(k*k!=s),den)
def qnorm(a):return norm_int(a,Q)
def qe(shape):
    # Conservative per-complex-entry rounding radius 1/Q.
    n=int(np.prod(shape));k=isqrt(n); return F(k+(k*k!=n),Q)
def bound_norm(x):
    a=qi(x);return qnorm(a)+qe(x.shape)
def intprod(a,b):
    # Exact int64 limb products with explicit worst-case overflow guard.
    ah,al=np.divmod(a,L);bh,bl=np.divmod(b,L)
    def m(x,y):
        assert x.shape[1]==y.shape[0]
        ma=int(np.max(np.abs(x)));mb=int(np.max(np.abs(y)))
        assert x.shape[1]*ma*mb < 2**63
        return (x@y).astype(object)
    return (m(ah,bh)*L+m(ah,bl)+m(al,bh))*L+m(al,bl)
def prod(a,b):
    return (intprod(a[0],b[0])-intprod(a[1],b[1]),intprod(a[0],b[1])+intprod(a[1],b[0]))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def qscaled(a):return tuple(x.astype(object)*Q for x in a)
def diagprod(a,b): # b is diagonal stored as a matrix; exact pairwise product
    br=np.diag(b[0]).astype(object);bi=np.diag(b[1]).astype(object)
    ar,ai=[x.astype(object) for x in a]
    return ar*br-ai*bi,ar*bi+ai*br
def mul_tail(a,b,ea,eb):return qnorm(a)*eb+qnorm(b)*ea+ea*eb
def mul_error(a,b,c):
    aq,bq,cq=qi(a),qi(b),qi(c)
    return norm_int(sub(prod(aq,bq),qscaled(cq)),Q*Q)+mul_tail(aq,bq,qe(a.shape),qe(b.shape))+qe(c.shape)
def eig_defects(A,V,lam):
    aq,vq,bq=qi(A),qi(V),qi(np.diag(lam)); eA,eV,eB=qe(A.shape),qe(V.shape),qe(bq[0].shape)
    ident=np.eye(V.shape[1]); iq=qi(ident)
    gram=norm_int(sub(prod(adj(vq),vq),qscaled(iq)),Q*Q)+mul_tail(adj(vq),vq,eV,eV)
    res=norm_int(sub(prod(aq,vq),diagprod(vq,bq)),Q*Q)+mul_tail(aq,vq,eA,eV)+mul_tail(vq,bq,eV,eB)
    return gram,res
def polar_eigen_error(A,V,lam):
    h,r=eig_defects(A,V,lam); assert h<1
    # Polar U: ||U-V||_F <= h. Vectors need not be exactly orthogonal.
    return h,r,r+(bound_norm(A)+max(abs(F(float(x))) for x in lam))*h

def resp_residual(H,W,V,Y,lam):
    h,w,v,y,b=map(qi,[H,W,V,Y,np.diag(lam)])
    eH,eW,eV,eY,eB=map(qe,[H.shape,W.shape,V.shape,Y.shape,b[0].shape])
    z=add(sub(prod(w,v),diagprod(y,b)),prod(h,y))
    return norm_int(z,Q*Q)+mul_tail(w,v,eW,eV)+mul_tail(y,b,eY,eB)+mul_tail(h,y,eH,eY)
def scalar_norm(x):return F(float(abs(x)))
def fmt(x):return float(x)
def spectral_gap(a,b,err):
    return min(abs(F(float(x))-F(float(y))) for x in a for y in b)-err

def target_roots(ve,dets,ev,orbitals):
    indices=[int(np.flatnonzero(dets[ev]==(3|(1<<k)))[0]) for k in orbitals]
    s=np.sum(abs(ve[indices,:])**2,axis=0);k=np.sort(np.argsort(s)[-2:]);return k,s[k]
def certify_case(tag,sha,subset_only=False):
    p=BASE/tag; arc=p/'original-artifact.zip';assert hashlib.sha256(arc.read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(arc) as z:
        assert z.testzip() is None
        for n in z.namelist():assert z.read(n)==(p/n).read_bytes()
    q=np.load(p/'ci_matrices.npz',allow_pickle=False);integ=np.load(p/'active_integrals.npz',allow_pickle=False)
    H,D,W,par,dets=[q[k] for k in ['H','D','W','parity','dets']]
    if subset_only:
        keep=np.flatnonzero(dets<2**12)
        H,D,W=[x[np.ix_(keep,keep)] for x in (H,D,W)]
        par,dets=par[keep],dets[keep]
        assert len(dets)==220
    ev=np.flatnonzero(par==1);od=np.flatnonzero(par==-1)
    def block(A,i,j):return A[np.ix_(i,j)]
    def herm(A):return (A+A.conj().T)/2
    A=herm(block(H,ev,ev));B=herm(block(H,od,od))
    D0=(block(D,ev,od)+block(D,od,ev).conj().T)/2
    W0=(block(W,od,ev)+block(W,ev,od).conj().T)/2
    # Power of two scaling preserves every binary64 weak matrix entry exactly.
    W0=W0*SCALE
    ea,va=np.linalg.eigh(A);eb,vb=np.linalg.eigh(B)
    a,wa=target_roots(va,dets,ev,[2,3]);b,wb=target_roots(va,dets,ev,[4,5]);assert not set(a)&set(b)
    print(tag,'full spectral certification',flush=True)
    hg,hr,eaerr=polar_eigen_error(A,va,ea);og,orr,eberr=polar_eigen_error(B,vb,eb)
    # Weyl error bound for every sorted eigenvalue.
    assert eaerr< F(1,10**5) and eberr<F(1,10**5)
    NW=bound_norm(W0);ND=bound_norm(D0)
    def targ(k):
        V=va[:,k];lam=ea[k]; other=np.delete(ea,k);h,r,f=polar_eigen_error(A,V,lam)
        delta=spectral_gap(lam,other,eaerr);assert delta>0
        eta=f/delta;assert eta<F(1,2)
        # R06 joint-eigenblock proof does not need Ritz equality: it uses
        # a Hermitian trial B_j and the full residual. Conservative rational constants.
        e=2*eta;d=2*(f+2*eta*eta*max(abs(F(float(x))) for x in lam))
        gap=spectral_gap(lam,eb,eberr)-d;assert gap>0
        Y=vb@((vb.conj().T@W0@V)/(lam[None,:]-eb[:,None]))
        R=resp_residual(B,W0,V,Y,lam)+NW*h
        ny=bound_norm(Y);z=(R+NW*e+ny*d)/gap
        return V,Y,dict(lam=lam.tolist(),h=h,f=f,delta=delta,eta=eta,e=e,d=d,gap=gap,R=R,ny=ny,z=z)
    Va,Ya,aa=targ(a);Vb,Yb,bb=targ(b)
    X=D0@Ya;Z=D0.conj().T@Va # Z†Yb is conjugate counterpart; use Yb† Z
    M1=Vb.conj().T@X;M2=Yb.conj().T@Z;M=M1+M2
    # Certify the rounded product evaluations; exact rational sum residual.
    er1=mul_error(D0,Ya,X)*bound_norm(Vb)+mul_error(Vb.conj().T,X,M1)
    er2=mul_error(D0.conj().T,Va,Z)*bound_norm(Yb)+mul_error(Yb.conj().T,Z,M2)
    m1q,m2q,mq=map(qi,[M1,M2,M]);esum=norm_int(sub(add(m1q,m2q),mq),Q)+3*qe(M.shape)
    eprod=er1+er2+esum
    # Response error including the small correction from non-orthonormal input columns.
    response=ND*(aa['z']+bb['z']+(bb['e']+bb['h'])*aa['ny']+(aa['e']+aa['h'])*bb['ny'])+eprod
    # Gram Gershgorin encloses both singular values of the exactly stored M.
    mg=prod(adj(mq),mq);den=Q*Q
    # Difference M†M - Mq†Mq in operator norm.
    gram_tail=mul_tail(adj(mq),mq,qe(M.shape),qe(M.shape))
    lo=min(F(int(mg[0][i,i]),den)-sum(F(abs(int(mg[0][i,j]))+abs(int(mg[1][i,j])),den) for j in range(2) if j!=i) for i in range(2))-gram_tail
    hi=max(F(int(mg[0][i,i]),den)+sum(F(abs(int(mg[0][i,j]))+abs(int(mg[1][i,j])),den) for j in range(2) if j!=i) for i in range(2))+gram_tail
    def sqrt_bound(x,upper):
        if x<=0:return F(0)
        v=x*Q*Q;k=isqrt(v.numerator//v.denominator)
        return F(k+(upper and F(k*k)<v),Q)
    low=max(F(0),sqrt_bound(lo,False)-response)/SCALE;high=(sqrt_bound(hi,True)+response)/SCALE
    # Floating diagnostics for parity leakage in original matrices. The
    # certified model is defined by the actual stored binary64 projected blocks.
    def maxabs(x):return float(np.max(abs(x)))
    diags={
      'H_hermiticity_max':maxabs(H-H.conj().T),'H_cross_max':maxabs(block(H,ev,od)),
      'H_cross_fro':float(np.linalg.norm(block(H,ev,od))),
      'D_even_max':maxabs(block(D,ev,ev)),'D_odd_max':maxabs(block(D,od,od)),
      'D_same_parity_fro':float(np.hypot(np.linalg.norm(block(D,ev,ev)),np.linalg.norm(block(D,od,od)))),
      'W_same_parity_fro':float(np.hypot(np.linalg.norm(block(W,ev,ev)),np.linalg.norm(block(W,od,od)))),
    }
    # Numerical intermediate-state groups: retain complete degenerate pairs.
    dv=va.conj().T@D0@vb;wv=vb.conj().T@W0@va
    pieces=np.array([np.array([[dv[i,k]*wv[k,j]/(ea[j]-eb[k])+wv[k,i].conj()*dv[j,k].conj()/(ea[i]-eb[k]) for j in a] for i in b])/SCALE for k in range(len(eb))])
    groups=[]
    for k,e in enumerate(eb):
        if not groups or abs(e-eb[groups[-1][0]])>1e-7:groups.append([])
        groups[-1].append(k)
    ranked=sorted([dict(indices=g,energy_Eh=float(np.mean(eb[g])),fro_au=float(np.linalg.norm(pieces[g].sum(axis=0)))) for g in groups],key=lambda x:x['fro_au'],reverse=True)
    # Compare retained two-p-multiplet subset of same archived spinors/integrals.
    restricted=(dets < 2**12); idx=np.flatnonzero(restricted);qe0=np.flatnonzero(par[idx]==1);qo0=np.flatnonzero(par[idx]==-1)
    def subset():
        if len(idx)==len(dets):return None
        he=herm(H[np.ix_(idx[qe0],idx[qe0])]);ho=herm(H[np.ix_(idx[qo0],idx[qo0])]);E,U=np.linalg.eigh(he);F0,V=np.linalg.eigh(ho)
        aa0,_=target_roots(U,dets[idx],qe0,[2,3]);bb0,_=target_roots(U,dets[idx],qe0,[4,5]);d=U.conj().T@D[np.ix_(idx[qe0],idx[qo0])]@V;w=V.conj().T@W[np.ix_(idx[qo0],idx[qe0])]@U
        x=np.array([[np.sum(d[i]*w[:,j]/(E[j]-F0)+w[:,i].conj()*d[j].conj()/(E[i]-F0)) for j in aa0] for i in bb0]);return dict(singular_values_au=np.linalg.svd(x,compute_uv=False).tolist(),excitation_Eh=float(E[bb0].mean()-E[aa0].mean()))
    out=dict(tag=tag,sha256=sha,dimension=len(H),even=len(ev),odd=len(od),spinors=12 if subset_only else len(integ['active']),diagnostics=diags,target_a_indices=a.tolist(),target_b_indices=b.tolist(),weights_a=wa.tolist(),weights_b=wb.tolist(),excitation_Eh=float(ea[b].mean()-ea[a].mean()),singular_values_au=(np.linalg.svd(M,compute_uv=False)/SCALE).tolist(),certified_both_singular_values_au=[float(low),float(high)],certificate_exact=[str(low),str(high)],relative_enclosure_width=float((high-low)/low) if low else None,spectral_error_even_Eh=float(eaerr),spectral_error_odd_Eh=float(eberr),full_eig_gram_bounds=[float(hg),float(og)],full_eig_residual_bounds=[float(hr),float(orr)],target_a={k:float(v) if isinstance(v,F) else v for k,v in aa.items()},target_b={k:float(v) if isinstance(v,F) else v for k,v in bb.items()},response_error_au=float(response/SCALE),arithmetic_error_au=float(eprod/SCALE),top_intermediate_clusters=ranked[:6],nested_p2=subset())
    print(json.dumps(out,indent=2),flush=True);return out
if __name__=='__main__':
    result={}
    for tag,sha in [('large-p2','81ee540293f80ef31587779c12e5b4529cf549c70ae32553d729538ca347a9da'),('small-p4','32bcee096adcc9346fc49dca4997c8e8e733ab197d5b8f07fe2bdd18aef32a9b')]:
        result[tag]=certify_case(tag,sha)
    result['small-p2-nested']=certify_case('small-p4','32bcee096adcc9346fc49dca4997c8e8e733ab197d5b8f07fe2bdd18aef32a9b',subset_only=True)
    a,b=map(F,result['small-p2-nested']['certificate_exact']);c,d=map(F,result['small-p4']['certificate_exact']);assert c>b
    result['nested_ratio_certificate']={'ratio_exact':[str(c/b),str(d/a)],'ratio_decimal':[float(c/b),float(d/a)]}
    (ROOT/'data/r08_matrix_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
