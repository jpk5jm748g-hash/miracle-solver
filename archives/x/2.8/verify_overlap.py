"""Exact binary and Gaussian-integer stabilizer overlap / compressed Gram compiler.
Python stdlib only for the compiler. NumPy is used only in optional finite checks.
Pauli convention: i**p X**x Z**z, bit 0 is the first binary coordinate.
"""
from fractions import Fraction as F
from itertools import combinations
import random, json, math, platform
from pathlib import Path

def parity(x): return x.bit_count() & 1
def mul(a,b):
    x,z,p=a; y,w,q=b
    return x^y,z^w,(p+q+2*parity(z&y))%4
def prod(gs,mask):
    a=(0,0,0)
    for j,g in enumerate(gs):
        if mask>>j&1:a=mul(a,g)
    return a
def sym(a,b):return parity((a[0]&b[1])^(a[1]&b[0]))
def vec(g,n):return g[0]|(g[1]<<n)
def add(basis,x,u=0):
    while x:
        p=x.bit_length()-1
        if p not in basis:basis[p]=(x,u);return True,u
        y,v=basis[p];x^=y;u^=v
    return False,u
def solve(cols,target):
    B={};ker=[]
    for i,c in enumerate(cols):
        ok,u=add(B,c,1<<i)
        if not ok:ker.append(u)
    u=0
    while target:
        p=target.bit_length()-1
        if p not in B:return None,ker
        v,w=B[p];target^=v;u^=w
    return u,ker
def rank(vs):
    B={}
    for v in vs:add(B,v)
    return len(B)
def basis_group(gs,n):
    B={}; out=[]
    for g in gs:
        assert g[2]%2==parity(g[0]&g[1]) and all(sym(g,h)==0 for h in out)
        x=vec(g,n); ok,u=add(B,x,1<<len(out))
        if ok:out.append(g)
        else:
            h=mul(prod(out,u&((1<<len(out))-1)),g)
            if h[2]==2:return None
            assert h==(0,0,0)
    return out

def overlap_signature(S,T,n):
    if S is None or T is None:return None
    r=rank([sum(sym(s,t)<<j for j,t in enumerate(T)) for s in S])
    _,ker=solve([vec(g,n) for g in S+T],0)
    for u in ker:
        if mul(prod(S,u&((1<<len(S))-1)),prod(T,u>>len(S)))==(0,0,2):return None
    return r

def upper_overlap(r):
    if r is None:return F(0)
    return F(1,2**(r//2))*(F(3,4) if r%2 else 1)
def row_certificate(groups,n):
    return max((sum(upper_overlap(overlap_signature(S,T,n)) for T in groups) for S in groups),default=F(0))

def orbit_basis(S,n,cap=4096):
    if S is None:return []
    assert 2**(n-len(S))<=cap
    B={}; X=[]; Z=[]
    for g in S:
        while g[0]:
            p=g[0].bit_length()-1
            if p not in B:B[p]=g;X.append(g);break
            g=mul(g,B[p])
        if not g[0]:Z.append(g)
    cols=[sum(((g[1]>>i)&1)<<j for j,g in enumerate(Z)) for i in range(n)]
    a,ker=solve(cols,sum((g[2]//2)<<j for j,g in enumerate(Z)));assert a is not None
    B2={}; extra=[]
    for g in X:assert add(B2,g[0])[0]
    for v in ker:
        if add(B2,v)[0]:extra.append(v)
    assert len(extra)==n-len(S)
    return [(a^xor_selected(extra,u),tuple(X)) for u in range(1<<len(extra))]
def xor_selected(cols,u):
    out=0
    for i,x in enumerate(cols):
        if u>>i&1:out^=x
    return out
def orbit_phase(orb,u):
    a,gs=orb;x,z,p=prod(gs,u);return (p+2*parity(z&a))%4

def imul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
I4=((1,0),(0,1),(-1,0),(0,-1))
def quad_from_eval(n,ev):
    c=ev(0)%4;l=[(ev(1<<i)-c)%4 for i in range(n)]; rows=[0]*n
    for i in range(n):
        for j in range(i+1,n):
            b=(ev((1<<i)|(1<<j))-c-l[i]-l[j])%4;assert b%2==0
            if b:rows[i]|=1<<j
    return c,l,rows
def qval(q,u):
    c,l,rows=q
    return (c+sum(l[i]+2*parity(rows[i]&u) for i in range(len(l)) if u>>i&1))%4
def gauss(q):
    fac=(1,0)
    while q[1]:
        c,l,rows=q;n=len(l);i=n-1; a=l[i]; L=sum(((rows[j]>>i)&1)<<j for j in range(i))
        if a%2:
            sign=-1 if a==1 else 1
            fac=imul(fac,(1,1 if a==1 else -1))
            q=quad_from_eval(i,lambda u,q=q,L=L,sign=sign:qval(q,u)+sign*parity(L&u))
        elif not L:
            if a==2:return (0,0)
            fac=imul(fac,(2,0));q=(c,l[:-1],[v&((1<<i)-1) for v in rows[:-1]])
        else:
            p=L.bit_length()-1; base=(a//2)<<p
            cols=[(1<<j)^(((L>>j)&1)<<p) for j in range(i) if j!=p]
            fac=imul(fac,(2,0));q=quad_from_eval(i-1,lambda u,q=q,base=base,cols=cols:qval(q,base^xor_selected(cols,u)))
    return imul(fac,I4[q[0]])
def gram_entry(A,B):
    a,gs=A;b,hs=B;p=len(gs)
    u,ker=solve([g[0] for g in gs+hs],a^b)
    if u is None:return (0,0)
    def ev(v):
        w=u^xor_selected(ker,v);return (orbit_phase(B,w>>p)-orbit_phase(A,w&((1<<p)-1)))%4
    return gauss(quad_from_eval(len(ker),ev))

def psd(A):
    A=[list(map(F,row)) for row in A]; n=len(A)
    for k in range(n):
        v=A[k][k]
        if v<0:return False
        if v==0:
            if any(A[k][j] for j in range(k+1,n)):return False
            continue
        for i in range(k+1,n):
            for j in range(i,n):
                A[i][j]-=A[k][i]*A[k][j]/v; A[j][i]=A[i][j]
    return True

def gram_data(groups,n,cap=4096):
    R=sum(0 if S is None else 2**(n-len(S)) for S in groups);assert R<=cap
    O=[o for S in groups for o in orbit_basis(S,n,cap)]
    B=[[gram_entry(a,b) for b in O] for a in O]
    D=[1<<len(a[1]) for a in O]
    return B,D

def upper_psd(B,D,t):
    r=len(D); A=[[F(0) for j in range(2*r)] for i in range(2*r)]
    for i in range(r):
        for j in range(r):
            re,im=B[i][j]; a=(t*D[i] if i==j else 0)-re; b=-im
            A[i][j]=A[i+r][j+r]=a;A[i][j+r]=-b;A[i+r][j]=b
    return psd(A)
def max_eigen_interval(B,D,m,bits=12):
    if not D:return F(0),F(0)
    lo,hi=F(0),F(m)
    assert upper_psd(B,D,hi)
    for _ in range(bits):
        mid=(lo+hi)/2
        if upper_psd(B,D,mid):hi=mid
        else:lo=mid
    return lo,hi

def run_checks():
    import numpy as np
    rng=random.Random(20261201)
    counts={'gauss_integer':0,'pair_overlap_exact':0,'orbit_gram_exact':0,'gram_psd_intervals':0,'tail_intervals':0}
    for n in range(11):
        for _ in range(20):
            q=(rng.randrange(4),[rng.randrange(4) for i in range(n)],[sum(rng.randrange(2)<<j for j in range(i+1,n)) for i in range(n)])
            vals=[I4[qval(q,u)] for u in range(1<<n)];assert gauss(q)==tuple(sum(v[i] for v in vals) for i in (0,1));counts['gauss_integer']+=1
    def random_group(n):
        s=rng.randrange(n+1); gs=[]
        while len(gs)<s:
            x,z=rng.randrange(1<<n),rng.randrange(1<<n);g=(x,z,(parity(x&z)+2*rng.randrange(2))%4)
            if all(not sym(g,h) for h in gs) and rank([vec(h,n) for h in gs+[g]])>len(gs):gs.append(g)
        return gs
    def projector_num(S,n):
        d=1<<n; re=np.zeros((d,d),dtype=np.int64);im=re.copy()
        if S is None:return re,im
        for u in range(1<<len(S)):
            x,z,p=prod(S,u)
            for a in range(d):
                v=I4[(p+2*parity(z&a))%4];re[a^x,a]+=v[0];im[a^x,a]+=v[1]
        return re,im
    def mm(A,B):return A[0]@B[0]-A[1]@B[1],A[0]@B[1]+A[1]@B[0]
    def amplitudes(o):
        a,gs=o;return {a^prod(gs,u)[0]:I4[orbit_phase(o,u)] for u in range(1<<len(gs))}
    for n in range(1,6):
        for j in range(30):
            S=random_group(n);T=random_group(n);r=overlap_signature(S,T,n)
            A=mm(mm(projector_num(S,n),projector_num(T,n)),projector_num(S,n))
            if r is None:assert not any(np.any(a) for a in A)
            else:
                assert any(np.any(a) for a in A)
                B=mm(A,A);fac=2**(2*len(S)+len(T)-r)
                assert all(np.array_equal(b,fac*a) for a,b in zip(A,B))
            counts['pair_overlap_exact']+=1
            for o in orbit_basis(S,n):
                for p in orbit_basis(T,n):
                    a,b=amplitudes(o),amplitudes(p);s=[0,0]
                    for x in a.keys()&b.keys():
                        v=imul((a[x][0],-a[x][1]),b[x]);s[0]+=v[0];s[1]+=v[1]
                    assert tuple(s)==gram_entry(o,p);counts['orbit_gram_exact']+=1
    # Contradictory and dependent generators.
    assert basis_group([(0,1,0),(0,1,2)],1) is None
    assert len(basis_group([(0,1,0),(0,1,0)],1))==1
    assert overlap_signature([(0,1,0)],[(0,1,2)],1) is None
    for _ in range(16):
        n=3;groups=[random_group(n) for j in range(3)];B,D=gram_data(groups,n)
        lo,hi=max_eigen_interval(B,D,3,bits=10)
        mats=[(lambda A,s:(A[0]+1j*A[1])/2**s)(projector_num(S,n),len(S)) for S in groups]
        v=np.linalg.eigvalsh(sum(mats))[-1]; assert float(lo)-1e-10<=v<=float(hi)+1e-10
        counts['gram_psd_intervals']+=1
        B,D=gram_data(groups[:2],n);lo,hi=max_eigen_interval(B,D,2,bits=10)
        tail=row_certificate(groups[2:],n);assert float(lo)-1e-10<=v<=float(hi+tail)+1e-10;counts['tail_intervals']+=1
    # Large width, rank-one contexts: full X and Z bases.
    n=80;S=[(1<<j,0,0) for j in range(n)];T=[(0,1<<j,0) for j in range(n)]
    assert overlap_signature(S,T,n)==n;B,D=gram_data([S,T],n);assert B[0][1]==(1,0) and D==[1<<80,1]
    # 8 pairwise intersecting affine-line contexts over GF(8), with 3-local parity gadgets.
    def fm(a,b):
        v=0
        while b:
            if b&1:v^=a
            b>>=1;a<<=1
            if a&8:a^=0b1011
        return v
    counts_line=[sum(y==(fm(t,x)^fm(t,t)) for t in range(8)) for x in range(8) for y in range(8)]
    assert max(counts_line)==2 and all(any(y==(fm(s,x)^fm(s,s))==(fm(t,x)^fm(t,t)) for x in range(8) for y in range(8)) for s,t in combinations(range(8),2))
    # Exact erasure identities of the generalized Shor two-dimensional code.
    erasures=0
    for s in (2,3,4):
        n=s*s; amps=[{},{}]
        for u in range(1<<s):
            x=sum(((1<<s)-1)<<(j*s) for j in range(s) if u>>j&1)
            amps[0][x]=1;amps[1][x]=(-1)**parity(u)
        for k in range(s):
            for sites in combinations(range(n),k):
                mask=sum(1<<j for j in sites)
                def red(a,b):
                    d={}
                    for x,v in amps[a].items():
                        for y,w in amps[b].items():
                            if ((x^y)&~mask)==0:
                                key=(x&mask,y&mask);d[key]=d.get(key,0)+v*w
                    return {k:v for k,v in d.items() if v}
                assert red(0,0)==red(1,1) and not red(0,1) and not red(1,0)
                erasures+=1
    counts['code_erasure_exact']=erasures
    return {'status':'PASS','python':platform.python_version(),'numpy':np.__version__,'checks':counts,'large_width_example':{'qubits':80,'rank_sum':2,'overlap':'2^-40','ground_energy':'(1-2^-40)/2'},'pairwise_certificate_counterexample':{'contexts':8,'max_satisfied':2,'minimum_rejection':'3/4','overlap_matrix':'all ones'},'note':'Integer checks and exact rational PSD bisection; eigvalsh comparisons are floating-point diagnostics only. No external solver.'}
if __name__=='__main__':
    result=run_checks(); print(json.dumps(result,indent=2));Path(__file__).with_name('OVERLAP_FINITE_CHECKS.json').write_text(json.dumps(result,indent=2)+'\n')
