#!/usr/bin/env python3
"""Exact rational checks for the persistent entanglement buffer and tensor graph bound.
No finite computation is used as a proof of the infinite-volume results.
Run from any directory; writes data/v15_exact_checks.json.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from collections import defaultdict
import json
import sympy as sy

ROOT=Path(__file__).resolve().parents[1]
# Rational nonmaximal pair: (3|00>+4|11>)/5; R is a non-Clifford rotation.
a,b=F(3,5),F(4,5)
def swapbit(x,i,j):
    return x ^ (((x>>i)^(x>>j))&1)*((1<<i)|(1<<j))

def swap(v,i,j):
    return {swapbit(x,i,j):c for x,c in v.items()}

def slotmap(K):
    M=K//2
    # Physical rail indices (A_1,...,A_M,B_1,...,B_M)
    return list(range(M))+list(range(K-1,M-1,-1))

def shift(v,K,reverse=False):
    M=K//2
    layers=[[(j,M+j) for j in range(M)],[(M+j,j+1) for j in range(M-1)]]
    if reverse: layers=layers[::-1]
    for layer in layers:
        for i,j in layer:
            for h in (0,K): v=swap(v,h+i,h+j)
    return v

def state(K,k):
    v={0:F(1)}
    for j in slotmap(K)[:k]:
        w={}
        for x,c in v.items():
            w[x]=a*c; w[x|(1<<j)|(1<<(K+j))]=b*c
        v=w
    return v

def prepare(v,K):
    # R on A_1 then CNOT to the adjacent other half.
    w=defaultdict(F)
    for x,c in v.items():
        if x&1: w[x^1]-=b*c; w[x]+=a*c
        else: w[x]+=a*c; w[x^1]+=b*c
    return {x^((1<<K) if x&1 else 0):c for x,c in w.items() if c}

def pop_outcome(v,K,z,w):
    # |0><z| x |0><w|: no discarded outcomes.
    mask=1|(1<<K)
    out={x&~mask:c for x,c in v.items() if (x&1)==z and ((x>>K)&1)==w}
    return out,sum(c*c for c in out.values())

def trans(K,p):
    q=1-p
    P=[[F(0) for _ in range(K+1)] for _ in range(K+1)]
    for k in range(K+1):
        P[k][min(k+1,K)]+=q; P[k][max(k-1,0)]+=p
    return P

def rank(A):
    A=[list(map(F,row)) for row in A]; m=len(A); n=len(A[0]); r=0
    for j in range(n):
        k=next((k for k in range(r,m) if A[k][j]),None)
        if k is None: continue
        A[r],A[k]=A[k],A[r]
        for k in range(r+1,m):
            if A[k][j]:
                c=A[k][j]/A[r][j]
                for l in range(j,n): A[k][l]-=c*A[r][l]
        r+=1
        if r==m:break
    return r

def exact_buffer():
    cases=0; outcomes=0; chain_cases=0; spectra=0; examples=[]
    for K in (2,4,6,8):
        for k in range(K+1):
            v=state(K,k)
            assert sum(c*c for c in v.values())==1
            # Schmidt probabilities from the actual amplitude array (one right bitstring per left).
            left=defaultdict(F)
            for x,c in v.items():
                assert (x>>K)==(x&((1<<K)-1)); left[x&((1<<K)-1)]+=c*c
            assert len(left)==2**k
            assert sum(w*w for w in left.values())==(a**4+b**4)**k
            w=shift(v,K)
            if k<K:w=prepare(w,K)
            assert w==state(K,min(K,k+1)); cases+=1
            tot=F(0)
            for z,y in product((0,1),repeat=2):
                w,prob=pop_outcome(v,K,z,y); tot+=prob; outcomes+=1
                if prob:
                    norm=(a if z==0 else b) if k else F(1)
                    assert norm**2==prob
                    assert shift({x:c/norm for x,c in w.items()},K,True)==state(K,max(k-1,0))
            assert tot==1;cases+=1
    x=sy.Symbol('x')
    for K in (2,4,6,8,16,32):
        for p in map(F,('1/10','1/3','1/2','2/3','9/10')):
            P=trans(K,p);r=(1-p)/p; Z=sum(r**j for j in range(K+1)); pi=[r**j/Z for j in range(K+1)]
            assert sum(pi)==1
            assert all(sum(row)==1 for row in P)
            assert all(pi[i]*P[i][j]==pi[j]*P[j][i] for i in range(K+1) for j in range(K+1))
            m=sum(j*pi[j] for j in range(K+1)); var=sum((j-m)**2*pi[j] for j in range(K+1))
            if r!=1:
                assert m==r/(1-r)-(K+1)*r**(K+1)/(1-r**(K+1))
                assert var==r/(1-r)**2-(K+1)**2*r**(K+1)/(1-r**(K+1))**2
            else:
                assert m==F(K,2) and var==F(K*(K+2),12)
            # Exact iteration from vacuum, checks each distribution and finite-time normalization.
            dist=[F(1)]+[F(0)]*K
            for t in range(12):
                dist=[sum(dist[i]*P[i][j] for i in range(K+1)) for j in range(K+1)]
                assert sum(dist)==1 and all(v>=0 for v in dist)
            chain_cases+=1
            if K<=8:
                M=sy.Matrix(P); F0,F1=sy.Integer(1),x
                for j in range(2,K+1):F0,F1=F1,sy.expand(x*F1-sy.Rational(p*(1-p))*F0)
                assert sy.expand(M.charpoly(x).as_expr()-(x-1)*F1)==0;spectra+=1
            if K==8 and p in (F(1,3),F(1,2),F(2,3)):
                examples.append({'K':K,'p':str(p),'mean_k':str(m),'variance_k':str(var),'mean_density':float(m/K)})
    return {'pure_state_push_pop_checks':cases,'pop_outcomes_checked':outcomes,'exact_stationary_chain_cases':chain_cases,'characteristic_polynomial_checks':spectra,'examples':examples,'nonclifford_pair_schmidt_probabilities':['9/25','16/25'],'nonclifford_pair_purity':'337/625'}

# General monitored circuit: 4 sites, 2 brickwork layers, three dense rational
# orthogonal two-qubit gates. Integer numerator vectors keep rank and Born ledger exact.
N=4
LAYERS=[[(0,1),(2,3)],[(1,2),(0,),(3,)]]
# R⊗R followed by a CNOT; integer numerator, denominator 25.
R=[[3,-4],[4,3]]
G=[[0]*4 for _ in range(4)]
for i,j in product(range(4),repeat=2):
    row=i^((2) if i&1 else 0)
    G[row][j]=R[i&1][j&1]*R[i>>1][j>>1]
assert all(sum(G[k][i]*G[k][j] for k in range(4))==(625 if i==j else 0) for i,j in product(range(4),repeat=2))

def gate(v,i,j):
    out=[0]*16
    for x,c in enumerate(v):
        if not c:continue
        l=((x>>i)&1)+2*((x>>j)&1); base=x&~((1<<i)|(1<<j))
        for k in range(4):out[base|((k&1)<<i)|((k>>1)<<j)]+=G[k][l]*c
    return out

def measure(v,rec):
    return [c if all(z==-1 or ((x>>i)&1)==z for i,z in enumerate(rec)) else 0 for x,c in enumerate(v)]

def graph_bound(mask1,mask2):
    # Node 0,1 at first layer; 2,3,4 at second; no edges across cut measured wires.
    # Second layer nodes 2=(1,2),3=(0),4=(3).
    g=[set() for _ in range(5)]; first=[0,0,1,1]; second=[3,2,2,4]
    for i in range(4):
        if not mask1[i]:
            u,v=first[i],second[i];g[u].add(v);g[v].add(u)
    def reachable(s):
        seen={s}; stack=[s]
        while stack:
            for v in g[stack.pop()]-seen:seen.add(v);stack.append(v)
        return seen
    right={second[i] for i in (2,3) if not mask2[i]}
    return sum(not mask2[i] and bool(reachable(second[i])&right) for i in (0,1))

def exact_brickwork():
    records=0; nonzero=0; zero=0; den=25**6
    ledgers=defaultdict(int); max_rank=0; rank_checks=0
    start=[1]+[0]*15
    v=gate(gate(start,0,1),2,3)
    for r1 in product((-1,0,1),repeat=4):
        w=gate(measure(v,r1),1,2)
        m1=tuple(z!=-1 for z in r1)
        for r2 in product((-1,0,1),repeat=4):
            records+=1; m2=tuple(z!=-1 for z in r2)
            y=measure(w,r2); norm=sum(c*c for c in y)
            ledgers[(m1,m2)]+=norm
            if not norm:zero+=1;continue
            nonzero+=1
            rk=rank([[y[l+4*r] for r in range(4)] for l in range(4)])
            bound=graph_bound(m1,m2)
            assert rk<=2**bound;rank_checks+=1;max_rank=max(max_rank,rk)
    assert len(ledgers)==256 and all(v==den for v in ledgers.values())
    return {'records':records,'nonzero_records':nonzero,'zero_records':zero,'exact_Born_mask_normalizations':len(ledgers),'exact_Schmidt_rank_graph_checks':rank_checks,'maximum_rank':max_rank,'conditional_probability_denominator':den}

if __name__=='__main__':
    result={'status':'PASS','buffer':exact_buffer(),'brickwork':exact_brickwork()}
    out=ROOT/'data'/'v15_exact_checks.json';out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
