#!/usr/bin/env python3
"""R18, full 10626D seam-gauge Kubo curvature. Exact dyadic residuals.
The R16 inertia certificate is the spectral-count input. Floating solvers
only propose vectors; all error comparisons and final interval are rational.
"""
from fractions import Fraction as F
from pathlib import Path
import itertools, json, math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator,cg
from scipy.linalg import eigh
from certify_R16_momentum_blocks import exact_h2,make_orbits,ST,INDEX,D,N,Lx,Ly
from diagnose_R16_static import exact_float_basis
from ed_fci import fermion_sign
ROOT=Path(__file__).resolve().parent.parent
S=2**40

def integer_current(axis):
    # 2J: derivative of e^{-i theta} T on the physical seam at theta=0.
    tr=[[[1,0],[0,-1]],[[1,1],[-1,-1]]][axis]
    ti=[[[0,1],[1,0]],[[0,0],[0,0]]][axis]
    edges=[(Lx-1,y,0,y) for y in range(Ly)] if axis==0 else [(x,Ly-1,x,0) for x in range(Lx)]
    terms=[]
    for x,y,u,v in edges:
        for a,b in itertools.product(range(2),repeat=2):
            j=2*(v*Lx+u)+a;i=2*(y*Lx+x)+b
            rr,ii=ti[a][b],-tr[a][b]
            if rr or ii:terms.extend(((j,i,rr,ii),(i,j,rr,-ii)))
    rows=[];cols=[];re=[];im=[]
    for c,s in enumerate(ST):
        for j,i,a,b in terms:
            z=fermion_sign(s,i,j)
            if z:
                t,sg=z;rows.append(INDEX[t]);cols.append(c);re.append(sg*a);im.append(sg*b)
    def m(v):return coo_matrix((np.array(v,dtype=np.int64),(rows,cols)),shape=(D,D)).tocsr()
    A,B=m(re),m(im);assert (A-A.T).nnz==0 and (B+B.T).nnz==0
    return A,B

def quant(V):return (np.rint(V.real*S).astype(np.int64),np.rint(V.imag*S).astype(np.int64))
def obj(Z):return tuple(x.astype(object) for x in Z)
def normsq(Z):return sum(int(x)**2 for A in Z for x in A.flat)
def matvec(A,B,Z):
    x,y=Z
    # Explicit integer overflow bound for sparse matrix multiplication.
    row=int(np.max(np.asarray((abs(A)+abs(B)).sum(axis=1))))
    assert row*max(int(np.max(np.abs(x))),int(np.max(np.abs(y))))<2**62
    return obj((A@x-B@y,A@y+B@x))
def adjmul(X,Y):
    a,b=obj(X);c,d=obj(Y)
    return a.T@c+b.T@d,a.T@d-b.T@c

def mul(X,Y):
    a,b=obj(X);c,d=obj(Y)
    return a@c-b@d,a@d+b@c

def plus(X,Y):return tuple(a+b for a,b in zip(X,Y))
def scale(X,c):return tuple(a*c for a in X)

def main():
    gapdata=json.loads((ROOT/'results/R16_momentum_blocks.json').read_text())
    assert gapdata['status']=='PASS' and gapdata['dimension']==D
    assert [sum(s['certificates'][j]['negative'] for s in gapdata['sector_counts'].values()) for j in range(2)]==[3,3]
    assert gapdata['cuts']==['-781/100','-151/20']
    for s in gapdata['sector_counts'].values():
        for c in s['certificates']:assert F(c['error_bound'])<F(c['margin'])
    g=F(13,50); a=F(-781,100); b=F(-151,20)
    A,B=exact_h2();H=(A+1j*B)/2;orbs=make_orbits(A,B)
    es=[];vs=[]
    for k in [(0,2),(1,0),(2,0)]:
        O=exact_float_basis(orbs,*k);h=(O.conj().T@H@O).toarray()
        e,u=eigh(h,subset_by_index=[0,0],driver='evr');es.append(e[0]);vs.append(O@u[:,0])
    V=np.column_stack(vs);E=np.array(es);Vq=quant(V);En=np.rint(E*S).astype(np.int64).astype(object)
    assert all(F(int(e),S)<a for e in En)
    R=plus(scale(matvec(A,B,Vq),S),scale(tuple(z*En[None,:] for z in obj(Vq)),-2))
    r2=F(normsq(R),4*S**4);r=F(1,10**8);assert r2<r*r
    G=adjmul(Vq,Vq);G=(G[0]-np.eye(3,dtype=np.int64).astype(object)*S*S,G[1]);eta2=F(normsq(G),S**4);eta=F(1,10**8);assert eta2<eta*eta
    delta=F(4,10**8);dx=F(1,10**7)
    assert r/g<delta and eta+delta**2<F(1,2)
    assert delta+2*(eta+delta**2)<dx
    assert F(normsq(Vq),S*S)<4
    # Shift the certified inertia cut upward without rerunning the eigensolver.
    shift=F(7,2000) # .0035
    for sec in gapdata['sector_counts'].values():
        c=sec['certificates'][1]
        assert F(c['margin'])-shift>F(c['error_bound'])+F(sec['gram_bound'])*shift
    emax=max(F(int(e),S) for e in En);emin=min(F(int(e),S) for e in En)
    assert emax-emin<1
    # Rayleigh quotient on span V: G(E-emax)+V*R.
    e3upper=emax+(eta+2*r)/(1-eta)
    assert e3upper<F(-781608,100000)
    e4lower=b+shift
    assert e4lower-e3upper>F(2695,10000)
    out={'E3_upper_exact':str(e3upper),'E4_strict_lower':str(e4lower),'origin_gap_strict_lower':'539/2000','status':'PASS','dimension':D,'g_strict_lower':str(g),'witness_residual_squared':str(r2),'gram_defect_fro_squared':str(eta2),'X_minus_V_fro_bound':str(dx),'energy_witness':[str(F(int(e),S)) for e in En]}
    Wqs=[];errs=[];wns=[]
    for ax,Jbound in [(0,4),(1,3)]:
        C,Dj=integer_current(ax);J=(C+1j*Dj)/2
        JV=J@V;rhs=JV-V@(V.conj().T@JV)
        ws=[]
        for j,e in enumerate(E):
            op=LinearOperator(H.shape,matvec=lambda z: H@z-e*z+4*V@(V.conj().T@z),dtype=complex)
            w,info=cg(op,rhs[:,j],rtol=2e-13,atol=1e-14,maxiter=1500);assert info==0,info
            ws.append(w)
        W=np.column_stack(ws);Wq=quant(W);Wqs.append(Wq)
        # (H W-W E)-(I-V V*) J V, denominator 2 S^3.
        JW=matvec(C,Dj,Vq) # 2S JV
        coeff=adjmul(Vq,JW) # 2S^2 V*JV
        lift=mul(Vq,coeff) # 2S^3 VV*JV
        RR=plus(scale(matvec(A,B,Wq),S*S),scale(tuple(z*En[None,:] for z in obj(Wq)),-2*S))
        RR=plus(plus(RR,scale(JW,-S*S)),lift)
        rw2=F(normsq(RR),4*S**6);rw=F(1,10**7);assert rw2<rw*rw,(ax,float(rw2))
        ov2=F(normsq(adjmul(Vq,Wq)),S**4);ov=F(1,10**7);assert ov2<ov*ov
        w2=F(normsq(Wq),S*S);wn=next(i for i in range(1,100) if w2<i*i);wns.append(F(wn))
        # ||Y|| <= J/g, ||V||_F < 2. Frobenius Sylvester bound.
        Y=F(Jbound)/g
        err=(rw+5*Jbound*delta+Y*r)/g+ov+dx*wn+Y*dx
        errs.append(err)
        out[f'axis_{ax}']={'residual_squared':str(rw2),'overlap_squared':str(ov2),'W_norm_squared':str(w2),'W_norm_upper':wn,'W_minus_YX_fro_bound':str(err)}
    inner=adjmul(Wqs[0],Wqs[1]);f0=F(-2*sum(int(inner[1][i,i]) for i in range(3)),S*S)
    err=2*(errs[0]*wns[1]+errs[1]*wns[0]+errs[0]*errs[1])
    lo=f0-err;hi=f0+err
    assert F(4879367,10**8)<lo<hi<F(4883480,10**8)
    out.update({'curvature_convention':'i Tr P[d_x P,d_y P], seam gauge, zero flux','curvature_approx_exact_dyadic':str(f0),'curvature_error_bound':str(err),'curvature_interval_exact':[str(lo),str(hi)],'curvature_interval_decimal':[float(lo),float(hi)],'scope':'local rank-three cluster geometry, no global Chern or thermodynamic transport claim'})
    # Also certify actual local compression for one orbital with same X.
    occ=np.array([s&1 for s in ST],dtype=np.int64)[:,None]
    T=adjmul(Vq,tuple(z*occ for z in Vq));trace=sum(int(T[0][i,i]) for i in range(3))
    centered=(T[0]*3-np.eye(3,dtype=np.int64).astype(object)*trace,T[1]*3)
    v2=F(normsq(centered),9*S**4);normerr=4*dx # orthogonal traceless projection in Fro norm; ||V||+||X||<3, use 4
    assert (F(3543,10000)+normerr)**2<v2<(F(3545,10000)-normerr)**2
    out['density_compression_fro_interval']=['3543/10000','3545/10000']
    out['density_compression_fro_squared_approx']=str(v2);out['density_compression_fro_error']=str(normerr)
    (ROOT/'results/R18_curvature.json').write_text(json.dumps(out,indent=2)+'\n')
    np.savez_compressed(ROOT/'results/R18_dyadic_witness.npz',V_real=Vq[0],V_imag=Vq[1],E=np.array(En,dtype=np.int64),Wx_real=Wqs[0][0],Wx_imag=Wqs[0][1],Wy_real=Wqs[1][0],Wy_imag=Wqs[1][1])
    print('PASS R18:',float(lo),float(hi),'density fro squared',float(v2),'W norms',wns,flush=True)
if __name__=='__main__':main()
