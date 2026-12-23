"""Outward binary64 interval certificate for the P1 model on stored binary64 vertices.
The solver proposes displacements; interval element integration and residuals certify them.
No smooth CAD/continuum enclosure. Requires IEEE-754 round-to-nearest with gradual underflow.
"""
import json, math, time, sys, hashlib
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
import r35_external_port_fem as f
NINF=-np.inf; PINF=np.inf
# All basic array operations use IEEE binary64, with nextafter outward.
def dn(x):return np.nextafter(x,NINF)
def up(x):return np.nextafter(x,PINF)
def point(x):return (np.asarray(x,dtype=np.float64),np.asarray(x,dtype=np.float64))
def plus(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def neg(a):return -a[1],-a[0]
def sub(a,b):return plus(a,neg(b))
def mul(a,b):
    w=[a[i]*b[j] for i in (0,1) for j in (0,1)]
    return dn(np.minimum.reduce(w)),up(np.maximum.reduce(w))
def div(a,b):
    assert np.all((b[0]>0)|(b[1]<0))
    return mul(a,(dn(1/b[1]),up(1/b[0])))
def take(a,i):return a[0][...,i],a[1][...,i]
def cat(xs,axis=-1):return tuple(np.stack([x[k] for x in xs],axis=axis) for k in (0,1))
def cross(a,b):return cat([sub(mul(take(a,(i+1)%3),take(b,(i+2)%3)),mul(take(a,(i+2)%3),take(b,(i+1)%3))) for i in range(3)])
def dot(a,b):return plus(plus(mul(take(a,0),take(b,0)),mul(take(a,1),take(b,1))),mul(take(a,2),take(b,2)))
def maxabs(a):return np.maximum(abs(a[0]),abs(a[1]))
def midrad(a):
    c=(a[0]+a[1])*.5
    r=up(np.maximum(c-a[0],a[1]-c))
    assert np.all(np.isfinite(c)) and np.all(r>=0)
    return c,r
# Exact-decimal inputs enclosed by neighboring binary64 numbers.
def rational(q):
    v=float(q); return (dn(v),up(v))
def sum_interval(a):
    n=a[0].size; assert n<2**30
    # n*2^-51 exceeds twice gamma_n for binary64 accumulation. Add tiny floor for subnormals.
    g=(n+2)*2.**-51
    lo=float(np.sum(a[0])); hi=float(np.sum(a[1]));
    s=float(np.sum(maxabs(a))); err=up(g*s+1e-290)
    return dn(lo-err),up(hi+err)
def norm_upper(a):
    w=maxabs(a); v=sum_interval((np.zeros_like(w),up(w*w)))[1]
    return up(np.sqrt(v))

def build():
    size=(96,36,3,3); x,t,m,n,nr=f.mesh(*size); T,tag,ni=f.constraints(size[0],size[1],n,nr)
    nred=ni+2; rr,cc=T.nonzero(); mapping=np.full(T.shape[0],-1,dtype=np.int32);mapping[rr]=cc
    rlist=[];clist=[]; kl=[]; kr=[]; ml=[]; mr=[]; minvol=np.inf
    for i0 in range(0,len(t),3000):
        tt=t[i0:i0+3000]; mm=m[i0:i0+len(tt)]; v=point(x[tt]); a,b,c=[sub((v[0][:,j,:],v[1][:,j,:]),(v[0][:,0,:],v[1][:,0,:])) for j in [1,2,3]]
        g1,g2,g3=cross(b,c),cross(c,a),cross(a,b); det=dot(a,g1); assert np.all((det[0]>0)|(det[1]<0));
        absdet=(np.where(det[0]>0,det[0],-det[1]),np.where(det[0]>0,det[1],-det[0])); vol=div(absdet,point(6)); minvol=min(minvol,float(np.min(vol[0])))
        g1,g2,g3=[div(g,(det[0][:,None],det[1][:,None])) for g in [g1,g2,g3]]; g0=neg(plus(plus(g1,g2),g3)); g=[g0,g1,g2,g3]
        # λ=μ, exact rational density and coefficients. Normalized dimensions.
        mu=(np.where(mm,dn(.0004),1.),np.where(mm,up(.0004),1.));rho=(np.where(mm,dn(1.1),1.),np.where(mm,up(1.1),1.))
        mv=div(mul(vol,rho),point(20)); kv=mul(vol,mu)
        nr_=len(tt); Kc=np.empty((nr_,12,12));Kr=np.empty_like(Kc);Mc=np.zeros_like(Kc);Mr=np.zeros_like(Kc)
        for i in range(4):
            for j in range(4):
                gg=dot(g[i],g[j])
                for a_ in range(3):
                    for b_ in range(3):
                        w=plus(mul(take(g[i],b_),take(g[j],a_)),mul(take(g[i],a_),take(g[j],b_)))
                        if a_==b_: w=plus(w,gg)
                        Kc[:,3*i+a_,3*j+b_],Kr[:,3*i+a_,3*j+b_]=midrad(mul(kv,w))
                        if a_==b_:Mc[:,3*i+a_,3*j+b_],Mr[:,3*i+a_,3*j+b_]=midrad(mul(mv,point(2 if i==j else 1)))
        dof=mapping[(3*tt[:,:,None]+np.arange(3)).reshape(nr_,12)]; r=np.repeat(dof,12,axis=1).ravel(); c_=np.tile(dof,(1,12)).ravel();mask=(r>=0)&(c_>=0)
        rlist.append(r[mask]);clist.append(c_[mask]);kl.append(Kc.ravel()[mask]);kr.append(Kr.ravel()[mask]);ml.append(Mc.ravel()[mask]);mr.append(Mr.ravel()[mask]);
        if i0%30000==0:print('interval assembly',i0,flush=True)
    r=np.concatenate(rlist);c=np.concatenate(clist); shape=(nred,nred)
    def sparse(x):return coo_matrix((x,(r,c)),shape=shape).tocsr()
    cnt=sparse(np.ones(len(r),dtype=np.int32)); count=cnt.data.astype(float); assert max(count)<2**30
    g=(count+2)*2.**-51
    def build_one(mid,rad):
        v=np.concatenate(mid); R=np.concatenate(rad); A=sparse(v); S=sparse(np.abs(v)); U=sparse(R)
        assert np.array_equal(A.indices,cnt.indices) and np.array_equal(A.indptr,cnt.indptr) and np.array_equal(S.indices,cnt.indices) and np.array_equal(U.indices,cnt.indices)
        # positive sums have same support even for explicit zeros. Radius includes exact-sum roundoff.
        U.data=up(up(U.data+up(g*U.data))+up(g*S.data)+1e-290)
        return A,U
    K,EK=build_one(kl,kr); M,EM=build_one(ml,mr)
    print('verified assembly',ni,'mass floor',minvol/20,'max entry count',max(count),'max error K/M',max(EK.data),max(EM.data),flush=True)
    # Retain exact vertex geometry and certificate for reproduction, without large sparse matrices.
    return K,EK,M,EM,ni,dn(minvol/20),{'min_volume_lower':minvol,'max_entry_terms':int(max(count)),'max_K_entry_radius':float(max(EK.data)),'max_M_entry_radius':float(max(EM.data)),'vertices_sha256':hashlib.sha256(x.tobytes()).hexdigest(),'tetrahedra_sha256':hashlib.sha256(t.tobytes()).hexdigest(),'constraints_sha256':hashlib.sha256(mapping.tobytes()).hexdigest()}

def product(A,E,v):
    c=A@v; g=(np.diff(A.indptr).astype(float)+2)*2.**-51
    S=abs(A)@abs(v); U=E@abs(v)
    # gamma bound includes product rounding and sum rounding; second inflation covers positive sums.
    err=up(up(U+up(g*U))+up(g*S)+1e-290)
    return dn(c-err),up(c+err)

def parameter(i):
    # PI enclosed by Machin alternating-series intervals, checked once below.
    pl=F('3.141592653589793238462643383279'); ph=F('3.141592653589793238462643383280');
    x=F(i-10,10000); w=1+x
    z=(F(2)*F('2345.1297')/100000)**2*w
    zl,zh=z*pl*pl,z*ph*ph
    zz=(dn(float(zl)),up(float(zh)))
    # sqrt intervals by exact endpoint comparisons (not reliance on libm accuracy).
    vv=math.sqrt(float(w))*1e-4; ll,lh=dn(dn(vv)),up(up(vv));assert F.from_float(float(ll))**2<=w/F(10**8)<=F.from_float(float(lh))**2
    return float(x),zz,(ll,lh)
def atan_bounds(x,n):
    s=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n)),F(0));t=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
a,b=atan_bounds(F(1,5),32);c,d=atan_bounds(F(1,239),12);assert F('3.141592653589793238462643383279')<16*a-4*d<16*b-4*c<F('3.141592653589793238462643383280')

def main():
    K,EK,M,EM,ni,mmin,meta=build(); z0=f.z0; ki=K[:ni,:ni].tocsc();mi=M[:ni,:ni].tocsc();kp=K[:ni,ni:].toarray();mp=M[:ni,ni:].toarray();lu=splu(ki-z0*mi); W=[lu.solve(np.c_[kp-z0*mp,mp])]
    for _ in range(5):W.append(lu.solve(mi@W[-1]))
    rows=[]; samples=json.loads((f.root/'results/r37_response.json').read_text())['rows']
    for i in range(21):
        x,z,lt=parameter(i); zz=sum(z)/2/(1+1j*sum(lt)/2);dz=zz-z0;B=sum(w*dz**j for j,w in enumerate(W));U=-B[:,:2]+dz*B[:,2:]
        # Floating proposals, not trusted as certificates.
        for _ in range(3):
            r=ki@U-zz*(mi@U)+kp-zz*mp; U-=lu.solve(r.real)+1j*lu.solve(r.imag)
        V=np.vstack([U,np.eye(2)]); res=[]; rn=[]
        for j in range(2):
            vr,vi=V[:,j].real,V[:,j].imag; kr=product(K,EK,vr);ki_=product(K,EK,vi);mr=product(M,EM,vr);mi_=product(M,EM,vi)
            R=sub(sub(kr,mul(z,mr)),mul(lt,ki_));I=plus(sub(ki_,mul(z,mi_)),mul(lt,kr));res.append((R,I));
            nr_=norm_upper((R[0][:ni],R[1][:ni]));nn=norm_upper((I[0][:ni],I[1][:ni]));rn.append(up(np.sqrt(up(up(nr_*nr_)+up(nn*nn)))))
        denom=dn(dn(dn(mmin*z[0])*lt[0])/2);assert denom>0
        re=[];im=[];err=[]
        for j in range(2):
            rrow=[];irow=[];erow=[]
            for k in range(2):
                R,I=res[k]; vr=point(V[:,j].real);vi=point(V[:,j].imag)
                re0=sum_interval(sub(mul(vr,R),mul(vi,I)));im0=sum_interval(plus(mul(vr,I),mul(vi,R))); corr=up(up(rn[j]*rn[k])/denom)
                re0=(dn(re0[0]-corr),up(re0[1]+corr));im0=(dn(im0[0]-corr),up(im0[1]+corr));rrow.append([float(q) for q in re0]);irow.append([float(q) for q in im0]);
                s=samples[4*i];dr=float(s['D_real'][j][k]);di=float(s['D_imag'][j][k]);erow.append(float(up(max(abs(dr-re0[0]),abs(dr-re0[1]))+max(abs(di-im0[0]),abs(di-im0[1])))))
            re.append(rrow);im.append(irow);err.append(erow)
        # L1 complex entry difference gives spectral norm bound by 2 max entry for 2x2.
        de=float(up(2*np.max(err)));rows.append({'i':i,'x':x,'D_real_interval':re,'D_imag_interval':im,'residual_l2_upper':list(map(float,rn)),'mass_coercivity_lower':float(denom),'difference_from_R35_reassembly_norm_upper':de}); print('verified',i,'Schur error',de,'residual',rn,flush=True)
        # Checkpoint every sample, so partially finished verification is preserved.
        out={'scope':__doc__,'mesh':[96,36,3,3],'ndof':ni,'assembly':meta,'mass_eigenvalue_lower':float(mmin),'rows':rows,'max_sample_error':max(r['difference_from_R35_reassembly_norm_upper'] for r in rows),'completed':len(rows)==21,'environment':{'python':sys.version,'numpy':np.__version__,'scipy':__import__('scipy').__version__}}
        (f.root/'results/r37_verified_discrete.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
