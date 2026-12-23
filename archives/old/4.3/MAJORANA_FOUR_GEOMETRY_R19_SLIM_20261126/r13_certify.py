#!/usr/bin/env python3
"""Validated R12 source-free root: integer matrix residual checks + rational
Taylor evaluations; LAPACK only proposes eigenvectors and a Newton inverse.
No interval claim relies on LAPACK accuracy. See R13 proof for error budgets.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from fractions import Fraction as F
import math,json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
import r12_verify as r
N,E,D=r.N,r.E,r.D; ne=r.n_elec; n=2*N+E
S=2**52; ROOT=Path(__file__).resolve().parent
# All evaluations use rational input and polynomial approximations.
def trig(x):
    assert abs(x)<=8
    re,im=F(1),F(0); t=F(1)
    for j in range(1,81):
        t=t*x/j
        if j%4==0: re+=t
        elif j%4==1: im+=t
        elif j%4==2: re-=t
        else: im-=t
    return re,im
# exp remainder < 3^8*8^81/81! < 10^-38, all arguments within 8.
assert F(3**8*8**81,math.factorial(81))<F(1,10**38)
def tanh_rat(x):
    assert abs(2*x)<=6
    t=F(1); y=t
    for j in range(1,81):t=t*(2*x)/j;y+=t
    return (y-1)/(y+1)
def zeros():return (np.zeros((ne,ne),dtype=object),np.zeros((ne,ne),dtype=object))
def add(A,i,j,re,im=0):
    A[0][i,j]+=round(re*S); A[1][i,j]+=round(im*S)
def hermadd(A,i,j,re,im):add(A,i,j,re,im);add(A,j,i,re,-im)
def bdg(h,p):
    hr,hi=h;pr,pi=p
    return (np.block([[hr,pr],[pr.T,-hr]]), np.block([[hi,pi],[-pi.T,hi]]))
# The lower-right block is -h.conj(); the lower-left block is p^dagger.
# All diagonal entries real and the upper-left block Hermitian.
def matdata(x):
    v,a,d=x[:N],x[N:N+E],x[N+E:]; h=zeros(); p=zeros(); z=zeros()
    dv=[zeros() for _ in range(N)];da=[zeros() for _ in range(E)];dd=[zeros() for _ in range(N)]
    phases=[F(str(y)) for y in r.theta]
    for i in range(N):
        wi=4*i; pi=wi+2
        for orb,mu,vz in [(0,F('0.16'),F('0.34')),(1,F('0.07'),F('0.06'))]:
            for s in (0,1):
                j=wi+2*orb+s;add(h,j,j,v[i]-mu+(-1)**s*vz);add(dv[i],j,j,F(1))
        for s in (0,1):hermadd(h,wi+s,pi+s,F('.23'),0)
        c,s=trig(phases[i]);add(p,pi,pi+1,d[i]*c,d[i]*s);add(p,pi+1,pi,-d[i]*c,-d[i]*s)
        add(dd[i],pi,pi+1,c,s);add(dd[i],pi+1,pi,-c,-s)
    for i,j,T,path in r.make_bonds(False):
        orb=0 if abs(T[0,0].real+.18)<1e-10 else 1
        coeff=[int(k) for k in path]; ang=-sum(k*b for k,b in zip(coeff,a))/2;c,s=trig(ang)
        hop=F('-.18') if orb==0 else F('-.11'); so=F('.035') if orb==0 else F(0)
        for u,w,t in [(0,0,hop),(1,1,hop),(0,1,so),(1,0,-so)]:
            I=4*i+2*orb+u; Q=4*j+2*orb+w
            hermadd(h,I,Q,t*c,t*s)
            for e,k in enumerate(coeff):
                if k:hermadd(da[e],I,Q,k*t*s/2,-k*t*c/2)
    return bdg(h,p),[bdg(m,z) for m in dv+da]+[bdg(z,m) for m in dd]
def adj(A):return A[0].T,-A[1].T
def mm(A,B):return A[0]@B[0]-A[1]@B[1],A[0]@B[1]+A[1]@B[0]
def sq(A):return sum(int(v)**2 for m in A for v in m.flat)
def diff(A,B):return A[0]-B[0],A[1]-B[1]
def numerical(A):return (A[0].astype(float)+1j*A[1].astype(float))/S
def scaled(U):return (np.rint(U.real*S).astype(np.int64).astype(object),np.rint(U.imag*S).astype(np.int64).astype(object))
# exact sum of matrix element products; each rational entry was rounded independently.
# at most 16 rounded contributions per entry; even 64x64 worst-case error <1e-12.
assert F(2*64*16,S)<F(1,10**12)
vg=[F(17,1000)*trig(F(i+1))[0] for i in range(N)]
G=np.asarray(r.G,dtype=object);C=np.asarray(r.C,dtype=object)
A=np.asarray(r.Apo,dtype=int).astype(object); L=C.T@C+70*np.eye(E,dtype=int).astype(object)
be=[F(str(x)) for x in r.bext];th=[F(str(x)) for x in r.theta]
b=C.T@np.array(be,dtype=object)+70*G@np.array(th,dtype=object)
def verified_F(x):
    H,der=matdata(x); hn=numerical(H); vals,U=eigh(hn,check_finite=False)
    Q=scaled(U); lam=np.rint(vals*S).astype(np.int64).astype(object)
    assert max(abs(int(k)) for k in lam)<F(5,2)*S
    unit=diff(mm(adj(Q),Q),(S*S*np.eye(D,dtype=int).astype(object),np.zeros((D,D),dtype=object)))
    res=diff(mm(H,Q),(Q[0]*lam,Q[1]*lam))
    # Exact integer tests of Frobenius residuals, <= 1e-12.
    assert sq(unit)*10**24<=S**4
    assert sq(res)*10**24<=S**4
    tv=np.array([round(S*tanh_rat(F(int(k),S))) for k in lam],dtype=object)
    T=mm((Q[0]*tv,Q[1]*tv),adj(Q))
    g=[]
    for dr,di in der:
        num=int(np.sum(T[0]*dr)+np.sum(T[1]*di));g.append(-F(num,4*S**4))
    for i in range(N):g[i]+=2
    v=np.array(x[:N],dtype=object);a=np.array(x[N:N+E],dtype=object);d=np.array(x[N+E:],dtype=object)
    vstat=-(A@(v-np.array(vg,dtype=object)))*F(1000,9)-2 # -nref
    astat=L@a-b;dstat=F(5,7)*d
    return np.array(g,dtype=object)+np.r_[vstat,astat,dstat]
def fracnorm2(v):return sum(t*t for t in v.flat)
def main():
    bonds=r.make_bonds(False);x=np.r_[r.v_gate,np.linalg.solve(r.Lem,r.LM_rhs),np.full(N,1.1)]
    for k in range(1000):
        y=r.fixed_point(x,bonds,eta_override=np.zeros(N),g_override=2.8)[0]
        z=.7*y+.3*x
        if np.max(abs(z-x))<1e-14:x=z;break
        x=z
    x=[F(str(round(float(t),12))) for t in x]
    f0=verified_F(x); h=F(1,10**6)
    # Hessian finite difference columns; analytic bound on third derivative 600.
    J=[]
    for i in range(n):
        p=x.copy();m=x.copy();p[i]+=h;m[i]-=h
        J.append((verified_F(p)-verified_F(m))/(2*h))
    J=np.array(J,dtype=object).T
    # ||error||_2 <= sqrt(n)*(600*h/2 + 1e-9/h) < .007.
    assert F(n)*(F(600)*h/2+F(1,10**9)/h)**2<F(7,1000)**2
    # Newton inverse from LAPACK, rounded rationally and independently checked.
    B0=np.linalg.inv(J.astype(float));B=np.array([[F(str(round(float(t),12))) for t in row] for row in B0],dtype=object)
    # Conservative bounds for ||B|| and ||I-B J||, using exact squared Frob norms.
    assert fracnorm2(B)<100
    R=np.eye(n,dtype=int).astype(object)-B@J
    assert fracnorm2(R)<F(1,10**12)
    radius=F(1,10**6); q=F(1,10**6)+10*(F(7,1000)+600*radius)
    # Verified residual at rational center, error <=1e-9 in l2.
    assert fracnorm2(f0)<F(1,10**16)
    assert 10*(F(1,10**8)+F(1,10**9))+q*radius<radius
    # Gershgorin on symmetrized center Hessian: positive (a,d) block.
    Q=(J+J.T)/2; sub=Q[N:,N:]
    lower=min(sub[i,i]-sum(abs(sub[i,j]) for j in range(len(sub)) if j!=i) for i in range(len(sub)))
    assert lower>F(1,10)
    local_lower=lower-F(7,1000)-600*radius
    assert local_lower>0
    # Compare separately against R12 numeric branch, and report honest scope.
    xd=np.array([float(t) for t in x]); out={'rational_center_decimal':[str(t) for t in x],
        'root_l2_radius':float(radius),'newton_contraction_upper':float(q),
        'verified_center_residual_l2_upper':1.1e-8,'verified_gradient_error_l2_upper':1e-9,
        'jacobian_center_error_upper':.007,'reduced_hessian_local_lower':float(local_lower),
        'pair_min_lower':float(min(x[N+E:])-radius),'pair_max_upper':float(max(x[N+E:])+radius),
        'normal_parent_second_moment_bound':.11,'all_nonzero_stationary_max_gap_lower':math.sqrt(3*(1-2/2.8-.11)),
        'status':'exact rational residual tests and analytic enclosures; local stable root; global nonzero minimizer existence separate'}
    (ROOT/'r13_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
