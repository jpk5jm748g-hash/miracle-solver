#!/usr/bin/env python3
"""Independent finite checks for the joint certificate.
Not a reimplementation of assignment testers or a quantum-PCP solver.
"""
from fractions import Fraction as F
from itertools import product, combinations
import random, json
from pathlib import Path
import sympy as sp


def modpoly(a,b):
    while a and a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a

class Field:
    def __init__(self,q):
        self.q=q; self.m=q.bit_length()-1
        assert q==1<<self.m
        self.p=next(p for p in range(q+1,2*q,2) if all(
            modpoly(p,d) for k in range(1,self.m//2+1)
            for d in range(1<<k,1<<(k+1))))
    def mul(self,a,b):
        x=0
        while b:
            if b&1: x ^= a
            a <<= 1
            if a&self.q: a ^= self.p
            b >>= 1
        return x
    def pow(self,a,k):
        x=1
        while k:
            if k&1: x=self.mul(x,a)
            a=self.mul(a,a); k>>=1
        return x
    def inv(self,a):
        assert a; return self.pow(a,self.q-2)
    def eval(self,p,a):
        x=0
        for c in p[::-1]: x=self.mul(x,a)^c
        return x
    def solve(self,A,b):
        B=[row[:]+[v] for row,v in zip(A,b)]; R=len(B); C=len(A[0]); piv=[]; i=0
        for j in range(C):
            k=next((k for k in range(i,R) if B[k][j]),None)
            if k is None: continue
            B[i],B[k]=B[k],B[i]; v=self.inv(B[i][j]); B[i]=[self.mul(v,x) for x in B[i]]
            for k in range(R):
                if k!=i and B[k][j]:
                    v=B[k][j]; B[k]=[x^self.mul(v,y) for x,y in zip(B[k],B[i])]
            piv.append(j); i+=1
            if i==R: break
        if any(not any(row[:-1]) and row[-1] for row in B): return None
        x=[0]*C
        for i,j in enumerate(piv): x[j]=B[i][-1]
        return x
    def decode_rs(self,y,n):
        t=(self.q-n)//2; A=[]; b=[]
        for a,ya in enumerate(y):
            p=[self.pow(a,i) for i in range(n+t)]
            A.append(p+[self.mul(ya,p[i]) for i in range(t)])
            b.append(self.mul(ya,p[t]))
        v=self.solve(A,b)
        if v is None: return None
        N=v[:n+t]; L=v[n+t:]+[1]; out=[0]*n
        for i in range(n-1,-1,-1):
            c=N[i+t]; out[i]=c
            for j,l in enumerate(L): N[i+j]^=self.mul(c,l)
        if any(N) or any(c not in (0,1) for c in out): return None
        return tuple(out)

class Codec:
    def __init__(self,n):
        self.n=n; q=1
        while q<4*max(n,1): q*=2
        self.field=Field(q); self.q=q; self.p=q*q
        self.had=[tuple((a&b).bit_count()%2 for b in range(q)) for a in range(q)]
    def encode(self,z):
        return tuple(bit for a in range(self.q) for bit in self.had[self.field.eval(z,a)])
    def decode(self,y):
        q=self.q; symbols=[]
        for i in range(0,len(y),q):
            block=y[i:i+q]
            symbols.append(min(range(q),key=lambda a:sum(u!=v for u,v in zip(block,self.had[a]))))
        z=self.field.decode_rs(symbols,self.n)
        if z is None or 32*sum(a!=b for a,b in zip(y,self.encode(z)))>self.p:
            return (0,)*self.n
        return z


def check_codec():
    rng=random.Random(20261125); counts={}; dist={}
    for n in (1,2,3,4,5,8):
        c=Codec(n); total=0
        # Check min distance over all nonzero messages by linearity.
        zero=c.encode((0,)*n)
        dmin=min(sum(a!=b for a,b in zip(c.encode(z),zero)) for z in product((0,1),repeat=n) if any(z))
        assert 8*dmin>=3*c.p; dist[n]={'length':c.p,'min_distance':dmin}
        for z in product((0,1),repeat=min(n,3)):
            z=tuple(z)+(0,)*max(0,n-3)
            enc=c.encode(z)
            assert c.decode(enc)==z; total+=1
            # Exercise exactly the certified radius, and smaller radii.
            for i in range(12):
                y=list(enc); k=c.p//32 if i%2==0 else rng.randint(0,c.p//32)
                for j in rng.sample(range(c.p),k): y[j]^=1
                assert c.decode(y)==z; total+=1
            # Concentrate errors in inner symbols (worst-case inner error pattern).
            y=list(enc)
            for j in range(c.p//32): y[j]^=1
            assert c.decode(y)==z; total+=1
        # Totality outside decoding balls.
        for _ in range(4):
            assert c.decode(tuple(rng.randrange(2) for _ in range(c.p))) in set(product((0,1),repeat=n)); total+=1
        counts[n]=total
    return counts,dist


def scalar_checks():
    cnt=0
    for i in range(513):
        f=F(i,512)
        for j in range(-4,5):
            approx=max(F(0),min(F(1),f+F(j,512)))
            m=(64*approx).__floor__(); lo=F(63,64)*F(m,64); hi=F(m,64)
            assert lo>=f-F(5,128) and hi<=f+F(1,128)
            assert F(1,8)+lo/2-F(3,32)-f/2-F(1,128)>=F(1,256)
            assert F(5,32)+f/2-(F(1,8)+hi/2)-F(1,128)>=F(5,256)
            cnt+=1
    return cnt


def block_checks():
    # A finite toy predicate list, not the asymptotic assignment tester:
    # three-bit repetition, a two-bit flag, one quantum block qubit.
    I=sp.eye(2); Z=sp.diag(1,-1); X=sp.Matrix([[0,1],[1,0]])
    effects=[(I+Z)/2,(I+X)/2,I/3]
    # E0,E1 fail to commute in the same qubit basis; their controlled output sectors are orthogonal.
    assert effects[0]*effects[1] != effects[1]*effects[0]
    def d(s): return int((s//4).bit_count()>=2)
    def clean(z): return (7*z)*4+z
    D=64; K=sp.zeros(D); P=sp.zeros(D); J=sp.zeros(128,D); V0=sp.zeros(D,4)
    for s in range(32):
        y=s//4; t=s%4; z=d(s)
        # 64 seeds: one always accepts valid flags; other seeds use the full toy word.
        G=sp.Rational(0) if (t==z and y==7*z) else sp.Rational(63,64)
        B=I if t==3 else (1-G)*effects[t]+G*I
        mat=I/8+B/2
        K[2*s:2*s+2,2*s:2*s+2]=mat
        P[2*s:2*s+2,2*s:2*s+2]=effects[z]
        garbage=s^clean(z)
        for u in range(2): J[(2*z+u)*32+garbage,2*s+u]=1
    for z in range(2):
        for u in range(2): V0[2*clean(z)+u,2*z+u]=1
    # Explicit rational orthogonal W mixes classical labels and block indices.
    W=sp.eye(4); W[0,0]=W[3,3]=sp.Rational(3,5); W[0,3]=-sp.Rational(4,5); W[3,0]=sp.Rational(4,5)
    assert W.T*W==sp.eye(4)
    V=V0*W.T; Jw=sp.kronecker_product(W,sp.eye(32))*J
    F0=W*sp.diag(effects[0],effects[1])*W.T
    assert J.T*J==sp.eye(D)
    assert V.T*V==sp.eye(4)
    B0=sp.zeros(128,4)
    for i in range(4): B0[i*32,i]=1
    assert Jw*V==B0
    assert Jw.T*sp.kronecker_product(F0,sp.eye(32))*Jw==P
    assert V.T*K*V==sp.eye(4)/8+F0/2
    L=K-sp.eye(D)/8-P/2+sp.eye(D)/128
    # Prove PSD via exact principal minors in each independent 2x2 block.
    for s in range(32):
        for A in (K[2*s:2*s+2,2*s:2*s+2], (sp.eye(D)-K)[2*s:2*s+2,2*s:2*s+2], L[2*s:2*s+2,2*s:2*s+2]):
            assert A[0,0]>=0 and A[1,1]>=0 and A.det()>=0
    # Stress both signs of a non-diagonal norm-1/64 perturbation of F0.
    # These test algebraic residuals even if an arbitrary signed perturbation leaves [0,I].
    for sign in (-1,1):
        R=sign*sp.kronecker_product(X,I)/64
        DF=Jw.T*sp.kronecker_product(F0+R,sp.eye(32))*Jw
        sres=K-sp.eye(D)*sp.Rational(3,32)-DF/2-sp.eye(D)/64
        cres=sp.eye(4)*sp.Rational(5,32)+(F0+R)/2-V.T*K*V-3*sp.eye(4)/128
        # Hermitian matrices in small dimensions: exact PSD via all characteristic polynomial coefficients.
        # PSD iff elementary symmetric eigenvalue polynomials are nonnegative for Hermitian A.
        def psd(A):
            coeff=(-A).charpoly().all_coeffs(); return all(v>=0 for v in coeff)
        assert psd(sres) and psd(cres)
    return {'physical_dimension':D,'logical_dimension':4,'classical_flag_cases':32,
            'exact_isometry_identity':True,'exact_full_pullback':True,'exact_encoded_energy':True,
            'block_psd_checks':96,'perturbation_psd_checks':4,'toy_predicates_not_pcpp':True}

if __name__=='__main__':
    counts,dist=check_codec(); scalars=scalar_checks(); blocks=block_checks()
    report={'status':'PASS','codec_checks':counts,'codec_total':sum(counts.values()),'distance':dist,
            'exact_scalar_checks':scalars,'quantum_block':blocks,
            'scope':'Finite corroboration only; assignment tester theorem invoked analytically; no general QPCP claim.'}
    path=Path(__file__).with_name('JOINT_FINITE_CHECKS.json'); path.write_text(json.dumps(report,indent=2)+'\n'); print(json.dumps(report,indent=2))
