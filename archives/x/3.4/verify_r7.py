#!/usr/bin/env python3
"""R7 exact generator certificates and finite-time floating pair checks.
All generator identities use integers or Fractions; expm_multiply is illustrative only.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
import json,csv,platform,math
import numpy as np
import scipy
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
ROOT=Path(__file__).resolve().parent

def add(x,y,L):return tuple((u+v)%L for u,v in zip(x,y))
def directions(d):return [tuple(s if i==a else 0 for i in range(d)) for a in range(d) for s in (-1,1)]
def rel_generator(x,L):
    # Unit rate per bond, two labels, one relative displacement.
    d=len(x);o=defaultdict(int);zero=(0,)*d
    for e in directions(d):
        y=add(x,e,L)
        if y!=zero:o[y]+=2
        else:o[tuple(-i%L for i in x)]+=1
    return o

def q(x,L):return sum(j*(L-j) for j in x)
checks=0
for d in (1,2,3):
    for L in (3,4,5,7):
        for x in product(range(L),repeat=d):
            if not any(x):continue
            adj=sum(j in (1,L-1) for j in x)==1 and sum(j!=0 for j in x)==1
            zero=sum(j==0 for j in x)
            got=sum(v*(q(y,L)-q(x,L)) for y,v in rel_generator(x,L).items())
            assert got==-4*d+4*L*zero+2*(L-1)*int(adj)
            checks+=1
# Exact two-dimer algebra: integer 2*P_triplet, block swap, current continuity.
Q=np.array([[2,0,0,0],[0,1,1,0],[0,1,1,0],[0,0,0,2]],dtype=np.int64)
I=np.eye(4,dtype=np.int64)
assert np.array_equal(Q@Q,2*Q) and np.trace(Q)==6
S=np.zeros((16,16),dtype=np.int64)
for i,j in product(range(4),repeat=2):S[j*4+i,i*4+j]=1
A=np.kron(Q,I);B=np.kron(I,Q)
assert np.array_equal(S@S,np.eye(16,dtype=np.int64))
assert np.array_equal(S@(A+B),(A+B)@S)
assert np.array_equal(S@A@S-A,B-A)
# Gibbs convex closure for two levels; explicit rational three-level counterexample.
p,q0=F(1,5),F(1,3);a=F(2,7)
assert a*(1-p)+(1-a)*(1-q0)==1-(a*p+(1-a)*q0)
# h = diag(0,1,2), exp(-beta)=1/2,1/3; equal mixture of normalized Gibbs states.
r1=[F(4,7),F(2,7),F(1,7)];r2=[F(9,13),F(3,13),F(1,13)]
r=[(x+y)/2 for x,y in zip(r1,r2)];assert r[1]**2<r[0]*r[2]
# Open-chain current polarization norm: exact finite sum and closed form.
for L in range(2,101):
    v=(F(5,4)*sum((F(i)-F(L+1,2))**2 for i in range(1,L+1))+sum((F(i)-F(L,2))**2 for i in range(1,L)))/L
    assert v==F((3*L-1)*(L-1),16)
# Independent finite open-chain moment algebra, no translation quotient.
def finite_act(P,L):
    out=defaultdict(int)
    terms=[(0,3<<i,2) for i in range(L-1)] + [(1<<i,0,2) for i in range(L)] + [(0,1<<i,1) for i in range(L)]
    for (x,z),v0 in P.items():
        yz=(x&z).bit_count()
        for u,v,w in terms:
            if ((u&z).bit_count()+(v&x).bit_count())%2==0:continue
            a,b=u^x,v^z
            ph=((u&v).bit_count()+yz-(a&b).bit_count()+2*(v&x).bit_count())%4
            assert ph in (1,3)
            out[a,b]+=(-1 if ph==1 else 1)*w*v0
    return {k:v for k,v in out.items() if v}
ms=json.loads((ROOT/'moments_r6.json').read_text());finite={}
for L in (20,21,22):
    P={}
    for i in range(L-1):P[1<<i,3<<i]=1;P[2<<i,3<<i]=-1
    norms=[]
    for r0 in range(7):
        norms.append(sum(c*c for c in P.values()))
        if r0<6:P=finite_act(P,L)
    finite[L]=norms
boundary=[]
for i in range(7):
    bulk=ms[i]['moment'];assert finite[21][i]-finite[20][i]==bulk==finite[22][i]-finite[21][i]
    c=finite[20][i]-20*bulk
    boundary.append({'order':2*i,'bulk_moment':bulk,'boundary_correction':c})
with (ROOT/'boundary_r7.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=boundary[0]);w.writeheader();w.writerows(boundary)
print('exact generator and boundary identities PASS',checks,boundary,flush=True)
# Floating illustration: two label process on 1D ring, exact generator but numerical exponential.
rows=[];tau=.03;C=F(4,3)
for L in (8,16,32,64):
    st=[(i,j) for i in range(L) for j in range(L) if i!=j];ix={x:i for i,x in enumerate(st)};rr=[];cc=[];vv=[]
    for a,(i,j) in enumerate(st):
        rates=defaultdict(int)
        for di in (-1,1):
            k=(i+di)%L
            if k==j:rates[(j,i)]+=1
            else:rates[(k,j)]+=1
            k=(j+di)%L
            if k!=i:rates[(i,k)]+=1
        for y,r0 in rates.items():rr.append(a);cc.append(ix[y]);vv.append(r0)
        rr.append(a);cc.append(a);vv.append(-sum(rates.values()))
    G=coo_matrix((vv,(rr,cc)),shape=(len(st),len(st))).tocsr();assert (G-G.T).nnz==0 and np.all(np.asarray(G.sum(axis=1))==0)
    p=.25+.1*np.cos(2*np.pi*np.arange(L)/L);f=np.array([p[i]*p[j] for i,j in st]);t=L*L*tau
    out=expm_multiply(t*G,f);pt=.25+.1*np.exp(-4*np.sin(np.pi/L)**2*t)*np.cos(2*np.pi*np.arange(L)/L)
    err=4*max(abs(out[ix[(i,(i+1)%L)]]-pt[i]*pt[(i+1)%L]) for i in range(L))
    bound=C*C*(F(1,8)+2*F(3,100))/(L-1)
    assert err<float(bound)+1e-10
    rows.append({'L':L,'tau':tau,'pair_trace_norm_error_float':float(err),'rigorous_upper_exact':str(bound),'rigorous_upper':float(bound)})
    print(rows[-1],flush=True)
with (ROOT/'stirring_r7.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
result={'status':'PASS','relative_generator_integer_checks':checks,'two_dimer_operator_checks':'PASS','three_level_non_Gibbs_exact_probabilities':list(map(str,r)),'open_polarization_checks':99,'boundary_moment_checks':14,'boundary_moments':boundary,'pair_simulations_float':rows,'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'external_solver':'none'}
(ROOT/'verification_r7.json').write_text(json.dumps(result,indent=2)+'\n')
