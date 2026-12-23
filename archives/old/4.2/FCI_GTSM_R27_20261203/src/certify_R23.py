#!/usr/bin/env python3
"""R23 portable replay of the Deepnote certificates.
New eigensolver witnesses are accepted only after integer/rational inequalities.
The root procedure reuses the full three-phase coefficient generator to check
both the symmetry plane and generic perturbations. Run on one live CPU kernel.
This consolidated replay was prepared after the successful external runs; the
external notebook contains the actual executed block sources and outputs.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations, product
from math import lcm, gcd
from functools import reduce
import json
import numpy as np
from scipy.sparse import coo_matrix, diags, eye
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
import certify_R19_interfaces as R19
from certify_R20_interfaces import parity_basis
ROOT=Path(__file__).resolve().parent.parent
S=2**22
T0=F(-61060064711,10**12); U0=F(1943320316281,10**12)
E0=F(-634185462401,125000000000); G0=F(2009,31250)

def parity():
    cuts={(0,0,0):'-4.91',(1,0,0):'-5.05',(0,1,0):'-5.05',(1,1,0):'-5.42',(0,0,1):'-5.155',(1,0,1):'-5.185',(0,1,1):'-5.20',(1,1,1):'-5.17'}
    out={}
    for a,b,c in product(range(2),repeat=3):
        A,B,den,st=R19.build(3,3,3,signx=(-1)**a,signy=(-1)**b,signphi=(-1)**c)
        ix={s:i for i,s in enumerate(st)};p=[];f=[]
        for s in st:
            occ=[j for j in range(18) if s>>j&1]
            dest=[2*(3*((-(j//6))%3)+(1-j//2%3)%3)+j%2 for j in occ]
            k=sum(j%2+a*(j//2%3==2)+b*(j//6!=0) for j in occ)
            k+=sum(dest[i]>dest[j] for i in range(3) for j in range(i+1,3))
            p.append(ix[sum(1<<j for j in dest)]);f.append((-1)**k)
        p=np.array(p);f=np.array(f)
        assert np.array_equal(p[p],np.arange(len(p))) and np.all(f*f[p]==1)
        for H in (A,B):assert (H[p,:][:,p].multiply(f[:,None]).multiply(f[None,:])-H).nnz==0
        cut=F(cuts[a,b,c]);K=A*cut.denominator-eye(len(p),dtype=np.int64)*(den*cut.numerator);J=B*cut.denominator
        records={};old=R19.S;R19.S=S
        try:
            for sign in (1,-1):
                W=parity_basis(p,f,sign);Ar=(W.T@K@W).tocsr();Ai=(W.T@J@W).tocsr()
                d=reduce(gcd,[int(k) for k in Ar.data]+[int(k) for k in Ai.data]);assert d>0
                Ar.data//=d;Ai.data//=d
                _,er,_,_,g,r=R19.witness(Ar,Ai,1)
                records[str(sign)]=R19.compare(er,g,r,F(0))
        finally:R19.S=old
        assert sum(v['negative'] for v in records.values())==6
        out[f'{a}{b}{c}']={'cut':str(cut),'counts':records,'det':(-1)**records['-1']['negative']}
    assert [out[k]['det'] for k in sorted(out)]==[1,-1,1,1,1,-1,1,1]
    return out

def parts_and_real_structure():
    st=[sum(1<<j for j in c) for c in combinations(range(18),3)];ix={s:i for i,s in enumerate(st)};n=len(st)
    T=[np.array([[1,1j],[1j,-1]]),np.array([[1,1],[-1,-1]])]
    edges=[(y*3+x,((y+dy)%3)*3+(x+dx)%3,ax,x,y) for y in range(3) for x in range(3) for ax,(dx,dy) in enumerate([(1,0),(0,1)])]
    rr=[[] for _ in range(4)];cc=[[] for _ in range(4)];vv=[[] for _ in range(4)];diag=[]
    for s in st:
        o=[(s>>j)&1 for j in range(18)];oc=[o[2*j]+o[2*j+1] for j in range(9)]
        diag.append(2*(sum(o[2*j+1]-o[2*j]+2*o[2*j]*o[2*j+1] for j in range(9))+sum(oc[a]*oc[b] for a,b,_,_,_ in edges)))
    for a,b,ax,x,y in edges:
        k=(2 if y==0 else 1) if ax==0 and x==0 else (3 if ax==1 and y==2 else 0)
        for j,l in product(range(2),repeat=2):
            u=2*b+j;w=2*a+l;am=T[ax][j,l]
            mask=((1<<max(u,w))-1)^((1<<(min(u,w)+1))-1)
            for i,s in enumerate(st):
                if s>>w&1 and not s>>u&1:
                    sg=(-1)**((s&mask).bit_count());rr[k].append(ix[s^(1<<u)^(1<<w)]);cc[k].append(i);vv[k].append(sg*am)
    A=[coo_matrix((vv[k],(rr[k],cc[k])),shape=(n,n)).tocsr() for k in range(4)]
    parts=[diags(diag)+A[0]+A[0].getH()]
    for a in A[1:]:parts.extend([a+a.getH(),1j*(a-a.getH())])
    p=[];f=[]
    for s in st:
        occ=[j for j in range(18) if s>>j&1];dest=[2*(3*(j//6)+(1-j//2%3)%3)+j%2 for j in occ]
        p.append(ix[sum(1<<j for j in dest)]);f.append((-1)**sum(dest[i]>dest[j] for i in range(3) for j in range(i+1,3)))
    p=np.array(p);f=np.array(f);assert np.array_equal(p[p],np.arange(n)) and np.all(f*f[p]==1)
    for k,a in enumerate(parts):
        assert (a-a.getH()).nnz==0
        assert (a.conjugate()[p,:][:,p].multiply(f[:,None]).multiply(f[None,:])-(-1 if k==6 else 1)*a).nnz==0
    Q=np.zeros((n,n),complex);k=0
    for i,j in enumerate(p):
        if j<i:continue
        if i==j:Q[i,k]=1 if f[i]==1 else 1j;k+=1
        else:
            Q[i,k]=1/np.sqrt(2);Q[j,k]=f[i]/np.sqrt(2);k+=1
            Q[i,k]=1j/np.sqrt(2);Q[j,k]=-1j*f[i]/np.sqrt(2);k+=1
    assert k==n
    return parts,p,f,Q

def unit(t):return ((1-t*t)/(1+t*t),-2*t/(1+t*t))
def deriv(t):return (-4*t/(1+t*t)**2,2*(t*t-1)/(1+t*t)**2)
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def bound(a,b):
    m=abs(a)+abs(b);return max(int(m.sum(0).max()),int(m.sum(1).max()))
def inverse_norm(a):
    n=len(a);a=[list(r)+[F(i==j) for j in range(n)] for i,r in enumerate(a)]
    for i in range(n):
        k=next(k for k in range(i,n) if a[k][i]);a[k],a[i]=a[i],a[k];z=a[i][i];a[i]=[w/z for w in a[i]]
        for j in range(n):
            if j!=i:
                z=a[j][i];a[j]=[w-z*v for w,v in zip(a[j],a[i])]
    return max(sum(abs(w) for w in r[n:]) for r in a)

def root():
    parts,p,f,Q=parts_and_real_structure();n=len(p)
    ar=[a.real.astype(np.int64).tocsr() for a in parts];ai=[a.imag.astype(np.int64).tocsr() for a in parts]
    rowsum=sum(int(np.asarray((abs(a)+abs(b)).sum(1)).max()) for a,b in zip(ar,ai))
    z,w=unit(T0),unit(U0);dz,dw=deriv(T0),deriv(U0)
    c=[F(1),*z,*mul(z,w),F(1),F(0)];ct=[F(0),*dz,*mul(dz,w),F(0),F(0)];cu=[F(0),F(0),F(0),*mul(z,dw),F(0),F(0)];cv=[F(0)]*6+[F(-2)]
    H=sum(float(z)*a.toarray() for z,a in zip(c,parts))/2;real=Q.conj().T@H@Q;assert abs(real.imag).max()<1e-12
    e,v=eigh(real.real,driver='evd',check_finite=False);v=Q@v
    ci=[int(z*S) for z in c];A=sum(z*a for z,a in zip(ci,ar));B=sum(z*a for z,a in zip(ci,ai));he=F(rowsum,2*S)
    er=np.rint(e*S).astype(np.int64);x=np.rint(v.real*S).astype(np.int64);y=np.rint(v.imag*S).astype(np.int64)
    assert int((x*x+y*y).sum(0).max())<2*S*S and 4*S*S<2**53
    xf=x.astype(float);yf=y.astype(float)
    gr=(xf.T@xf+yf.T@yf).astype(np.int64)-S*S*np.eye(n,dtype=np.int64);gi=(xf.T@yf-yf.T@xf).astype(np.int64)
    gram=F(bound(gr,gi),S*S);assert gram<F(1,2)
    assert (rowsum*S+2*int(abs(er).max()))*2*S<2**62
    res=F(bound(A@x-B@y-2*x*er,A@y+B@x-2*y*er),2*S*S)
    inertia=[]
    for cut,k in [(E0-G0,5),(E0+G0,7)]:
        ds=[F(int(z),S)-cut for z in er];err=gram*max(map(abs,ds))+2*res+2*he;mar=min(map(abs,ds));assert err<mar and sum(z<0 for z in ds)==k
        inertia.append({'cut':str(cut),'negative':k,'error':str(err),'margin':str(mar)})
    W=2**42;X=np.rint(v[:,5:7].real*W).astype(np.int64).astype(object);Y=np.rint(v[:,5:7].imag*W).astype(np.int64).astype(object)
    assert np.array_equal(X[p,:]*f[:,None],X) and np.array_equal(-Y[p,:]*f[:,None],Y)
    Gx=X.T@X+Y.T@Y;assert not np.any(X.T@Y-Y.T@X)
    G=[[F(int(Gx[i,j]),W*W) for j in range(2)] for i in range(2)];gv=max(sum(abs(G[i][j]-int(i==j)) for j in range(2)) for i in range(2));assert gv<F(1,2)
    def spdot(a,V):
        r=np.zeros(V.shape,dtype=object)
        for i in range(n):
            for k in range(a.indptr[i],a.indptr[i+1]):r[i,:]+=int(a.data[k])*V[a.indices[k],:]
        return r
    acts=[(spdot(a,X)-spdot(b,Y),spdot(a,Y)+spdot(b,X)) for a,b in zip(ar,ai)]
    def apply(c):
        d=lcm(*(z.denominator for z in c));aa=[int(z*d) for z in c]
        return sum(a*z[0] for a,z in zip(aa,acts)),sum(a*z[1] for a,z in zip(aa,acts)),2*d
    R,I,d=apply(c);D=lcm(d,E0.denominator);RR=R*(D//d)-X*int(E0*D);II=I*(D//d)-Y*int(E0*D)
    res2=F(sum(int(z)**2 for z in RR.flat)+sum(int(z)**2 for z in II.flat),D*D*W*W);rho=F(1,10**10);assert res2<rho*rho
    def proj(R,I,d):
        a=X.T@R+Y.T@I;b=X.T@I-Y.T@R;assert np.array_equal(a,a.T) and np.array_equal(b,-b.T)
        return [F(int(z),d*W*W) for z in (a[0,0],a[1,1],a[0,1],b[0,1])]
    C0=proj(RR,II,D);Dt,Du,Dv=[proj(*apply(z)) for z in (ct,cu,cv)];Ge=[-G[0][0],-G[1][1],-G[0][1],F(0)]
    L=list(map(list,zip(Dt,Du,Dv,Ge)));assert all(z[2]==0 for z in L[:3]) and all(L[3][i]==0 for i in (0,1,3));L3=[[z[i] for i in (0,1,3)] for z in L[:3]]
    j3,j4=inverse_norm(L3),inverse_norm(L);assert j3<154 and j4<154 and max(map(abs,C0))<F(5,10**11)
    return {'inertia':inertia,'gram':str(gram),'full_residual':str(res),'matrix_error':str(he),'pair_residual_squared':str(res2),'pair_gram':str(gv),'C0':[str(z) for z in C0],'L':[[str(z) for z in a] for a in L],'inverse_norm_3':str(j3),'inverse_norm_4':str(j4)}

if __name__=='__main__':
    with threadpool_limits(limits=1):
        result={'parity':parity(),'root':root()}
    (ROOT/'results/R23_replay.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: R23 parity and local exact certificates')
