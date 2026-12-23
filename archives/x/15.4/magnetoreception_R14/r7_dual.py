"""Exact integer residual certificate for reduced 36-dimensional two-environment proxy.
Hamiltonian is rounded to a specified dyadic grid; exact residual bound and
exact dyadic-input perturbation allowance. Floating solve is only a candidate.
"""
import r6_trajectories as r6
import r5_local as r5
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve
from fractions import Fraction as F
import json
D=2**48
# Pair of integer arrays for Gaussian-integer arithmetic.
def pair(a): return (np.asarray(a.real,dtype=object),np.asarray(a.imag,dtype=object))
def roundpair(a):
    a=(a+a.conj().T)/2
    return tuple(np.rint(q*D).astype(np.int64).astype(object) for q in (a.real,a.imag))
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def neg(a): return (-a[0],-a[1])
def scale(a,k): return (a[0]*k,a[1]*k)
def mul(a,b): return (a[0]@b[0]-a[1]@b[1],a[0]@b[1]+a[1]@b[0])
def I(a):return (-a[1],a[0])
def comm(a,b):return add(mul(a,b),neg(mul(b,a)))
def anti(a,b):return add(mul(a,b),mul(b,a))
def row_bound(a):return int(max(np.sum(np.abs(a[0])+np.abs(a[1]),axis=1)))
def intpair(a):return tuple(np.rint(q).astype(np.int64).astype(object) for q in (a.real,a.imag))
def block(O,i):return r6.r3.embed(O,i,[2,3,2,3])
def cert(theta):
    M=r6.build([r6.r3.A[0]],[r6.r3.B[0]],theta)
    H=[m.toarray() for m in M['H']];P=M['P'].toarray();d=36;E=sp.eye(d*d,format='csc',dtype=complex)
    L0=r5.liou(H[0],1.2,.7,True);L1=r5.liou(H[1],.9,1.1,True)
    L=sp.bmat([[L0-.8*E,.3*E],[.8*E,L1-.3*E]],format='csc')
    y=spsolve(-L.getH(),np.r_[r5.vec(1.2*P),r5.vec(.9*P)])
    X=[roundpair(r5.mat(z)) for z in np.split(y,2)]; HH=[roundpair(h) for h in H]
    # P=P2/2. Ks+Kt projector sum K=K20/20.
    P2=intpair(2*P); Id=intpair(np.eye(d,dtype=complex));
    # D[O]X = (2 O X O - {O^2,X})/(2 scale^2) for integer O.
    # electron O=2 Sz (scale^2=4); nuclear O=sqrt(2) Ix/Iy or Iz.
    J=[]
    for idx,rate10 in [(0,4),(2,6)]:J.append((intpair(block(np.diag([1,-1]),idx)),F(rate10,10*8)))
    nx=np.array([[0,1,0],[1,0,1],[0,1,0]],complex)
    ny=np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]],complex)
    nz=np.diag([1,0,-1]).astype(complex)
    for idx in (1,3):
        for o,sq in [(nx,2),(ny,2),(nz,1)]:J.append((intpair(block(o,idx)),F(3,20*2*sq)))
    # common denominator 160 D^2 covers all rate denominators including 80.
    den=160*D*D
    errs=[]; hdiff=[]
    for s,(ks10,kt10,lam10) in enumerate([(12,7,8),(9,11,3)]):
        K20=add(scale(Id,2*kt10),scale(P2,ks10-kt10))
        R=scale(I(comm(HH[s],X[s])),160)
        R=add(R,scale(anti(K20,X[s]),-den//(40*D)))
        R=add(R,scale(P2,ks10*(den//20)))
        R=add(R,scale(add(X[1-s],neg(X[s])),lam10*(den//(10*D))))
        for o,c in J:
            f=c*F(den,D); assert f.denominator==1
            R=add(R,scale(add(scale(mul(mul(o,X[s]),o),2),neg(anti(mul(o,o),X[s]))),f.numerator))
        assert np.array_equal(R[0],R[0].T) and np.array_equal(R[1],-R[1].T)
        errs.append(F(row_bound(R),den))
        # Exact row-sum upper bound for perturbation from Hermitian part of stored binary64 H to dyadic H.
        dif=[]
        for i in range(d):
            a=F(0)
            for j in range(d):
                rr=(F(float(H[s][i,j].real))+F(float(H[s][j,i].real)))/2
                ii=(F(float(H[s][i,j].imag))-F(float(H[s][j,i].imag)))/2
                a+=abs(rr-F(int(HH[s][0][i,j]),D))+abs(ii-F(int(HH[s][1][i,j]),D))
            dif.append(a)
        hdiff.append(max(dif))
    tr=mul(P2,X[0]); center=F(int(np.trace(tr[0])),2*D*9)
    assert int(np.trace(tr[1]))==0
    # Residual for quantized H: |R|<=eps K with K>=0.7 I.
    residual=max(errs)/F(7,10)
    # Hamiltonian perturbation bound (R3): operator norm difference/kmin.
    perturb=max(hdiff)/F(7,10)
    radius=residual+perturb
    def frac(x): return [x.numerator,x.denominator]
    return dict(theta=theta,center=float(center),residual=float(residual),hamiltonian_rounding=float(perturb),radius=float(radius),lower=float(center-radius),upper=float(center+radius),center_exact=frac(center),radius_exact=frac(radius),residual_row_exact=[frac(q) for q in errs],H_rounding_row_exact=[frac(q) for q in hdiff])
if __name__=='__main__':
    a,b=cert(0),cert(90)
    def f(a):return F(*a)
    center=f(b['center_exact'])-f(a['center_exact']); radius=f(a['radius_exact'])+f(b['radius_exact'])
    out=dict(d=36,grid='2^-48',directions=[a,b],contrast=float(center),contrast_radius=float(radius),contrast_interval=[float(center-radius),float(center+radius)],contrast_center_exact=[center.numerator,center.denominator],contrast_radius_exact=[radius.numerator,radius.denominator],negative=bool(center+radius<0))
    assert out['negative'];open('r7_dual.json','w').write(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
