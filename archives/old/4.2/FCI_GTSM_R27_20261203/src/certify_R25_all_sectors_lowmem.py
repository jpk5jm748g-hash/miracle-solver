#!/usr/bin/env python3
"""Certified 3x5 count below -9.8 by translation orbits, exact dyadic
character enclosure, and integer Gram residual; rank-one update in (1,1).
No reliance on floating indexed eigenvalues or numerical Cholesky success alone.
"""
import itertools as it,math,json,sys,gc,time
from fractions import Fraction as F
from pathlib import Path
import numpy as np, scipy
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
from scipy.linalg import cholesky
from scipy.linalg.blas import zgemm
from threadpoolctl import threadpool_limits
X,Y,N=3,5,5;M=X*Y;D=math.comb(2*M,N);SCALE=2**20

def main():
    O=np.array(list(it.combinations(range(2*M),N)),dtype=np.int64);S=np.sum(1<<O,axis=1);ix=np.argsort(S);S=S[ix];O=O[ix]
    idx=lambda a:np.searchsorted(S,a)
    occ=(S[:,None]>>np.arange(2*M))&1;n=occ[:,::2]+occ[:,1::2]
    di=2*np.sum(occ[:,1::2]-occ[:,::2]+2*occ[:,::2]*occ[:,1::2],axis=1)
    T=[[[1,1j],[1j,-1]],[[1,1],[-1,-1]]];rows=[];cols=[];values=[]
    for y,x in it.product(range(Y),range(X)):
        a=y*X+x
        for ax,(dx,dy) in enumerate(((1,0),(0,1))):
            b=((y+dy)%Y)*X+(x+dx)%X;di+=2*n[:,a]*n[:,b]
            for j,k in it.product(range(2),repeat=2):
                u,w=2*b+j,2*a+k;sel=np.flatnonzero((occ[:,w]==1)&(occ[:,u]==0));mask=((1<<max(u,w))-1)^((1<<(min(u,w)+1))-1)
                sg=1-2*(np.bitwise_count(S[sel]&mask).astype(np.int64)%2);q=idx(S[sel]^(1<<u)^(1<<w));v=sg*T[ax][j][k]
                rows.extend((q,sel));cols.extend((sel,q));values.extend((v,np.conj(v)))
    H=coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),shape=(D,D)).tocsr()+diags(di,dtype=np.int64)
    H.eliminate_zeros();assert (H-H.getH()).nnz==0
    assert np.all(H.data.real==np.rint(H.data.real)) and np.all(H.data.imag==np.rint(H.data.imag))
    hbound=int(np.asarray((abs(H.real)+abs(H.imag)).sum(1)).max());assert hbound<=50
    del rows,cols,values,occ,n,di
    def lift(perm):
        o=perm[O];sg=np.ones(D,dtype=np.int8)
        for i,j in it.combinations(range(N),2):sg*=1-2*(o[:,i]>o[:,j]).astype(np.int8)
        return idx(np.sum(1<<o,axis=1)),sg
    orb=[];sgn=[];moves=list(it.product(range(X),range(Y)))
    for dx,dy in moves:
        p,s=lift(np.array([2*(((j//2//X+dy)%Y)*X+(j//2%X+dx)%X)+j%2 for j in range(2*M)]));orb.append(p);sgn.append(s)
    orb=np.array(orb);sgn=np.array(sgn)
    for a in (Y,1):
        p,s=orb[a],sgn[a];Z=H[p,:][:,p].multiply(s[:,None]).multiply(s[None,:])-H;Z.eliminate_zeros();assert Z.nnz==0
    # Exact reflection covariance, including fermionic and orbital signs.
    for axis in (0,1):
        if axis==0:perm=np.array([2*((j//2//X)*X+(-(j//2%X))%X)+j%2 for j in range(2*M)])
        else:perm=np.array([2*((-(j//2//X))%Y*X+j//2%X)+j%2 for j in range(2*M)])
        p,s=lift(perm)
        if axis==1:s=s*(1-2*((O%2).sum(1)%2)).astype(np.int8)
        Z=H.conjugate()[p,:][:,p].multiply(s[:,None]).multiply(s[None,:])-H;Z.eliminate_zeros();assert Z.nnz==0
    reps=np.flatnonzero(np.min(orb,axis=0)==np.arange(D));R=len(reps)
    # Exact rational trig enclosures: Machin identity plus alternating atan.
    def atan_bounds(q):
        z=F(1,q);s=sum((-1)**j*z**(2*j+1)/F(2*j+1) for j in range(40));return s,s+z**81/81
    a,b=atan_bounds(5);c,d=atan_bounds(239);pl=16*a-4*d;pu=16*b-4*c
    assert F(314159265358979323846,10**20)<pl<pu<F(314159265358979323847,10**20)
    pp=(pl+pu)/2;roots=[];tol=F(1,SCALE)
    for r in range(M):
        rr=(r if r<=7 else r-15);z=-2*rr*pp/15
        co=sum((-1)**j*z**(2*j)/math.factorial(2*j) for j in range(30));si=sum((-1)**j*z**(2*j+1)/math.factorial(2*j+1) for j in range(30))
        rem=F(4)**60/math.factorial(60)+2*(pu-pl);assert rem<tol/1000
        x=round(co*SCALE);y=round(si*SCALE);assert abs(F(x,SCALE)-co)+rem<tol and abs(F(y,SCALE)-si)+rem<tol
        roots.append(complex(x,y))
    # Orbits and their compatibility are determined by exact integer character exponents.
    seen=np.ones((M,R),dtype=bool)
    for j in range(1,M):seen[j]=np.all(orb[j,reps]!=orb[:j,reps],axis=0)
    size=seen.sum(0);stab=orb[:,reps]==reps
    assert np.all(sgn[:,reps][stab]==1) and np.all(size*stab.sum(0)==M)
    shifted=(H+diags(np.full(D,19,dtype=np.int64),dtype=np.int64)).tocsr();del H,O,S
    results=[];selected=[(0,1),(0,2),(1,0),(1,1),(1,2)]
    if len(sys.argv)>2:selected=[tuple(map(int,sys.argv[2].split(',')))]
    for kx,ky in selected:
        exp=np.array([(kx*dx*5+ky*dy*3)%15 for dx,dy in moves]);keep=np.all(~stab | (exp[:,None]==0),axis=0);r=len(reps[keep]);gg=size[keep].astype(np.int64)
        idxj,idxc=np.where(seen[:,keep]);data=np.array(roots)[exp[idxj]]*sgn[idxj,reps[keep][idxc]]
        W=coo_matrix((data,(orb[idxj,reps[keep][idxc]],idxc)),shape=(D,r)).tocsr();assert W.nnz==gg.sum() and np.all(np.diff(W.indptr)<=1)
        assert 15*4*(hbound+19)*SCALE*SCALE<2**53
        C=(W.getH()@shifted@W).tocsr();C.eliminate_zeros();assert np.all(C.data.real==np.rint(C.data.real)) and np.all(C.data.imag==np.rint(C.data.imag));assert (C-C.getH()).nnz==0
        # ||C/S^2 - W_true^*(H2+19I)W_true|| < 5000/S.
        # Approximate coefficient errors <1/S per real and imag. True column
        # norms <=sqrt(15), disjoint support => operator error <8/S.
        rooterr=F(5000,SCALE)
        maxC=int(max(abs(C.data.real).max(),abs(C.data.imag).max()))
        print('sector',kx,ky,'dim',r,'gram_min',int(gg.min()),'nnz',C.nnz,flush=True)
        u=None;maxu2=0
        if (kx,ky)==(1,1):
            with threadpool_limits(limits=1):
                e,v=eigsh(C/(SCALE*SCALE),k=1,which='SA',tol=1e-10,ncv=30,maxiter=1000)
            u=np.rint(v[:,0].real*8*SCALE)+1j*np.rint(v[:,0].imag*8*SCALE)
            # Bound all real and imaginary integer components of outer product.
            ur=u.real.astype(np.int64);ui=u.imag.astype(np.int64);maxu2=int((ur*ur+ui*ui).max());assert maxC+maxu2<2**53
        with threadpool_limits(limits=4):
            L=C.toarray(order='F');L/=SCALE*SCALE
            if u is not None:
                for i in range(0,r,192):L[i:i+192]+=u[i:i+192,None]*u.conj()[None,:]/(SCALE*SCALE)
            L=cholesky(L,lower=True,overwrite_a=True,check_finite=False)
            L.real*=SCALE;L.imag*=SCALE;np.rint(L.real,out=L.real);np.rint(L.imag,out=L.imag)
            assert max(abs(L.real).max(),abs(L.imag).max())<2**26
            sqmax=0
            for i in range(0,r,128):
                v=L[i:i+128];rr=np.zeros(v.shape[0],dtype=np.int64)
                for j0 in range(0,r,512):
                    x=v[:,j0:j0+512].real.astype(np.int64);y=v[:,j0:j0+512].imag.astype(np.int64);mx=int(max(abs(x).max(),abs(y).max()));assert 2*x.shape[1]*mx*mx<2**62
                    part=np.sum(x*x+y*y,axis=1,dtype=np.int64);assert np.all(rr<2**62-part);rr+=part
                sqmax=max(sqmax,int(rr.max()))
            assert sqmax+maxC+maxu2<2**53
            err=0; row_sums=np.zeros(r,dtype=np.int64)
            # Compute lower block triangle and count the transpose block exactly.
            for i in range(0,r,512):
                j=min(i+512,r);Z=zgemm(1,L[i:j,:j],L[:j,:j],trans_b=2);Z-=C[i:j,:j].toarray()
                if u is not None:Z-=u[i:j,None]*u.conj()[None,:j]
                assert np.all(Z.real==np.rint(Z.real)) and np.all(Z.imag==np.rint(Z.imag));mx=int(max(abs(Z.real).max(),abs(Z.imag).max()));assert 2*r*mx<2**62
                zz=abs(Z.real.astype(np.int64))+abs(Z.imag.astype(np.int64))
                rs=zz.sum(axis=1,dtype=np.int64);cs=zz[:,:i].sum(axis=0,dtype=np.int64)
                assert np.all(row_sums[i:j]<2**62-rs) and np.all(row_sums[:i]<2**62-cs)
                row_sums[i:j]+=rs;row_sums[:i]+=cs
                err=int(row_sums.max())
                if i%2048==0:print('  Gram',i,'partial resid',err/(SCALE*SCALE),flush=True)
        resid=F(err,SCALE*SCALE);margin=F(3,5)*int(gg.min())-resid-rooterr;assert margin>0,(resid,rooterr,margin)
        rec={'sector':[kx,ky],'dimension':r,'gram_min':int(gg.min()),'gram_max':int(gg.max()),'root_scale':SCALE,'root_error_bound':str(rooterr),'max_row_norm_squared':sqmax,'max_C_component':maxC,'max_rank_one_component_bound':maxu2,'residual_numerator':err,'residual_bound':str(resid),'positive_margin':str(margin),'rank_one_update':u is not None,'negative_count_upper_at_minus_9_8':int(u is not None)}
        results.append(rec);print('PASS',json.dumps(rec),flush=True)
        if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps({'status':'PASS_SO_FAR','completed':results,'dimension':D,'h2_row_bound':hbound,'roots_integer':[[int(x.real),int(x.imag)] for x in roots]},indent=2)+'\n')
        del L,C,W,u,Z,v,x,y,zz;gc.collect()
    if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps({'status':'PASS','completed':results,'dimension':D,'h2_row_bound':hbound,'roots_integer':[[int(x.real),int(x.imag)] for x in roots]},indent=2)+'\n')
if __name__=='__main__':main()
