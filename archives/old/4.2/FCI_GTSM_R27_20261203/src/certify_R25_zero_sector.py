#!/usr/bin/env python3
"""Exact a posteriori positive-form certificate for the (0,0) 3x5 sector.
Floating Cholesky proposes an integer dyadic factor; integer Gram residual
and a rational shift certify a strict lower spectral bound. No full count.
"""
import itertools as it, math, json, time, sys, platform
from fractions import Fraction as F
from pathlib import Path
import numpy as np, scipy
from scipy.sparse import coo_matrix, diags, csr_matrix
from scipy.linalg import cholesky
from threadpoolctl import threadpool_limits

def main():
    X,Y,N=3,5,5; M=X*Y; D=math.comb(2*M,N)
    O=np.array(list(it.combinations(range(2*M),N)),dtype=np.int64); S=np.sum(1<<O,axis=1); ix=np.argsort(S); S=S[ix];O=O[ix]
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
    H=coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),shape=(D,D)).tocsr()+diags(di)
    H.eliminate_zeros(); assert (H-H.getH()).nnz==0
    # All matrix entries Gaussian integers, sparse products below exact binary64 limit.
    assert np.all(H.data.real==np.rint(H.data.real)) and np.all(H.data.imag==np.rint(H.data.imag))
    rowmax=int(np.asarray((abs(H.real)+abs(H.imag)).sum(1)).max());assert rowmax<100
    del rows,cols,values,occ,n,di
    def lift(perm):
        o=perm[O];sg=np.ones(D,dtype=np.int8)
        for i,j in it.combinations(range(N),2):sg*=1-2*(o[:,i]>o[:,j]).astype(np.int8)
        return idx(np.sum(1<<o,axis=1)),sg
    orb=[];sgn=[]
    for dx,dy in it.product(range(X),range(Y)):
        p,s=lift(np.array([2*(((j//2//X+dy)%Y)*X+(j//2%X+dx)%X)+j%2 for j in range(2*M)]));orb.append(p);sgn.append(s)
    orb=np.array(orb);sgn=np.array(sgn)
    for a in (Y,1):
        p,s=orb[a],sgn[a];Z=H[p,:][:,p].multiply(s[:,None]).multiply(s[None,:])-H;Z.eliminate_zeros();assert Z.nnz==0
    reps=np.flatnonzero(np.min(orb,axis=0)==np.arange(D)); R=len(reps)
    W=coo_matrix((sgn[:,reps].ravel().astype(np.int64),(orb[:,reps].ravel(),np.tile(np.arange(R),M))),shape=(D,R)).tocsr();W.eliminate_zeros()
    count=np.asarray(abs(W).sum(0)).ravel();keep=count>0;reps=reps[keep];W=W[:,keep].tocsr();W.data=np.sign(W.data).astype(np.int64);R=W.shape[1]
    G=(W.T@W).tocsr();g=G.diagonal();assert (G-diags(g)).nnz==0 and np.all(g>=1)
    assert np.all(W[reps,:].diagonal()==1)
    for a in (Y,1):
        p,s=orb[a],sgn[a];Z=W[p,:].multiply(s[:,None])-W;Z.eliminate_zeros();assert Z.nnz==0
    print('Fock dimension',D,'zero sector dimension',R,'orbit sizes',np.unique(g).tolist(),flush=True)
    # Independent rank check: character trace average of the exact signed translations.
    tr=sum(int(s[p==np.arange(D)].sum()) for p,s in zip(orb,sgn));assert tr==M*R
    p,s=lift(np.array([2*(j//2//X*X+(-j//2%X))+j%2 for j in range(2*M)])) if False else lift(np.array([2*((j//2//X)*X+(-(j//2%X))%X)+j%2 for j in range(2*M)]))
    assert np.array_equal(p[p],np.arange(D)) and np.all(s*s[p]==1)
    Z=H.conjugate()[p,:][:,p].multiply(s[:,None]).multiply(s[None,:])-H;Z.eliminate_zeros();assert Z.nnz==0
    # J acts by a signed permutation on the integer orbit columns.
    WJ=W[p,:].multiply(s[:,None]).tocsr();J=WJ[reps,:].tocsr();assert np.all(np.diff(J.indptr)==1) and np.all(abs(J.data)==1)
    j=J.indices.copy();sg=J.data.copy();assert np.array_equal(j[j],np.arange(R)) and np.all(sg*sg[j]==1)
    assert (W@J-WJ).nnz==0
    a=[];b=[];c=[];k=0
    for i,l in enumerate(j):
        if l<i:continue
        if l==i:a.append(i);b.append(k);c.append(1 if sg[i]==1 else 1j);k+=1
        else:
            a.extend([i,l,i,l]);b.extend([k,k,k+1,k+1]);c.extend([1,sg[i],1j,-1j*sg[i]]);k+=2
    assert k==R
    U=coo_matrix((c,(a,b)),shape=(R,R)).tocsr(); V=(W@U).tocsr();assert (V.conjugate()[p,:].multiply(s[:,None])-V).nnz==0
    VG=(V.getH()@V).tocsr();gg=VG.diagonal().real.astype(np.int64);assert (VG-diags(gg)).nnz==0
    # All sparse products involve <=30 signed unit coefficients per column,
    # H row absolute sum <100: exact integer binary64 accumulations.
    assert np.max(np.diff(V.tocsc().indptr))<=2*M and 2*M*rowmax<2**53
    C=(V.getH()@H@V).tocsr(); C.eliminate_zeros(); assert np.all(C.data.imag==0) and np.all(C.data.real==np.rint(C.data.real)); C=C.real.astype(np.int64);assert (C-C.T).nnz==0
    del H,W,U,V,orb,sgn,O,S,VG,G,WJ,J
    # Cholesky witness of C+19*G = 2 V*(H+9.5)V. May fail harmlessly.
    B=(C+diags(19*gg,dtype=np.int64)).tocsr();B.sort_indices();SCALE=2**20
    print('real congruence dimension',R,'Gram range',int(gg.min()),int(gg.max()),'nnz',B.nnz,flush=True)
    with threadpool_limits(limits=4):
        dense=B.toarray(order='F').astype(np.float64,order='F',copy=False)
        L=cholesky(dense,lower=True,overwrite_a=True,check_finite=False);del dense
        print('Cholesky witness generated',flush=True)
        np.multiply(L,SCALE,out=L);np.rint(L,out=L)
        assert np.max(abs(L))<2**26
        # Exact row squared norm via int64 blocks, each block safe, aggregate safe
        # by exact nonnegative summation of at most R entries of squares <2^52.
        sqmax=0
        for i in range(0,R,128):
            v=L[i:i+128].astype(np.int64)
            # Every row square sum must fit int64; sum in groups <=512.
            rr=np.zeros(v.shape[0],dtype=np.int64)
            for j0 in range(0,R,512):
                vv=v[:,j0:j0+512];mx=int(abs(vv).max(initial=0));assert vv.shape[1]*mx*mx<2**62
                part=np.sum(vv*vv,axis=1,dtype=np.int64);assert np.all(rr<2**62-part);rr+=part
            sqmax=max(sqmax,int(rr.max()))
        assert sqmax+int(abs(B.data).max())*SCALE*SCALE<2**53
        # All entries of integer Gram L L^T are exact in binary64 by Cauchy-Schwarz:
        # absolute sum of each dot product <= max row squared norm < 2^53.
        # Subtraction of integer target entries also exact by same strict bound.
        err=0
        for i in range(0,R,192):
            k=min(i+192,R);Z=L[i:k]@L.T
            Z-=B[i:k].toarray().astype(np.float64)*(SCALE*SCALE)
            mx=int(abs(Z).max(initial=0));assert R*mx<2**62
            assert np.all(Z==np.rint(Z));err=max(err,int(np.sum(abs(Z.astype(np.int64)),axis=1,dtype=np.int64).max()))
            if i%1920==0: print('Gram panel',i,'max residual row sum / scale^2',err/(SCALE*SCALE),flush=True)
    margin=F(3,5)*int(gg.min()); resid=F(err,SCALE*SCALE)
    assert resid<margin,(resid,margin)
    # For all v, C+19G >= -resid I, so C+(98/5)G >0.
    result={'status':'PASS','dimension':D,'zero_sector_dimension':R,'gram_min':int(gg.min()),'gram_max':int(gg.max()),'integer_row_bound_H2':rowmax,'scale':SCALE,'max_integer_row_squared_norm':sqmax,'max_target_abs':int(abs(B.data).max()),'residual_row_sum_numerator':err,'residual_bound':str(resid),'positive_margin':str(margin-resid),'certified_lower_energy':'-49/5','numpy':np.__version__,'scipy':scipy.__version__,'python':platform.python_version(),'scope':'zero-momentum sector only; finite spectral obstruction via rank-three flux-selection theorem'}
    print(json.dumps(result),flush=True)
    if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
