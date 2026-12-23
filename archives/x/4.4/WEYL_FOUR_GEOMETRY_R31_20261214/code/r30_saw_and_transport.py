"""R30: exact self-avoiding path counts, rational threshold certificate,
and finite magnetic Weyl checks of the clean conserved-current trial.
Run: python code/r30_saw_and_transport.py
No external solver. Matrix checks are double-precision, not limit proofs.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from fractions import Fraction as F
from math import factorial
from itertools import product
from pathlib import Path
import json,platform
import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.special import gamma
D=((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
ROOT=Path(__file__).resolve().parents[1]
# Predecessor at -incoming, current at origin. Track transverse/axial last step.
counts=[[[0]*9 for j in range(2)] for i in range(2)]
for i in range(2):
    prev=tuple(-x for x in D[4*i]); seen={prev,(0,0,0)}
    def dfs(v,n,z,last):
        if n==8:
            counts[i][last][z]+=1;return
        for j,d in enumerate(D):
            w=tuple(v[k]+d[k] for k in range(3))
            if w in seen:continue
            seen.add(w);dfs(w,n+1,z+int(j>=4),int(j>=4));seen.remove(w)
    dfs((0,0,0),0,0,0)
# Independent enumeration of all non-reversing direction words, then test
# distinctness of the completed vertex list (no prefix self-avoidance pruning).
other=[[[0]*9 for j in range(2)] for i in range(2)]
for i in range(2):
    start=4*i
    def words(seq,last):
        if len(seq)==8:
            x,y,z=(0,0,0); pts=[tuple(-v for v in D[start]),(0,0,0)]
            for j in seq:
                a,b,c=D[j];x+=a;y+=b;z+=c;pts.append((x,y,z))
            if len(set(pts))==10:other[i][int(last>=4)][sum(j>=4 for j in seq)]+=1
            return
        for j in range(6):
            if j!=(last^1):words(seq+(j,),j)
    words((),start)
assert other==counts
assert sum(map(sum,counts[0]))==sum(map(sum,counts[1]))
# Exact rational certificate. Machin formula lower bound for pi.
def atan_partial(x,n):return sum(((-1)**k*x**(2*k+1)/ (2*k+1) for k in range(n)),F(0))
pi_lower=16*atan_partial(F(1,5),8)-4*atan_partial(F(1,239),3)
assert pi_lower>F(314159,100000)
assert F(797885,10**6)**2>2/F(314159,100000)
assert sum(F(12)**k/factorial(k) for k in range(21))>100000
# x=u^4, upper Taylor polynomial of even degree 60; Gaussian tail <10^-5.
I=4*sum(((-1)**k*F(3,2)**(8*k+1)/(2**k*factorial(k)*(8*k+1)) for k in range(61)),F(0))
Gupper=F(797885,10**6)*(I+F(1,100000))
assert Gupper<F(3278,1000)
q=F(59461,100000);assert q**4>F(1,8)
w=[F(1),F(10835,10000)];R=90100
A=[[sum(F(x)*q**k for k,x in enumerate(cell)) for cell in row] for row in counts]
ratios=[sum(A[i][j]*w[j] for j in range(2))/w[i] for i in range(2)]
assert all(x<R for x in ratios)
assert R>4**8
assert 6*w[1]/4*F(5,4)**7<8
beta=F(3278,1000)**8*R/F(33)**6
assert beta<F(991,1000)**8<1
# Independent periodic magnetic finite matrix for the trial B = sin(q) h0.
sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]],complex);sz=np.diag([1.,-1.]);I2=np.eye(2)
hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2]
shape=(4,4,8);sites=list(product(*(range(n) for n in shape)));idx={p:i for i,p in enumerate(sites)};N=len(sites)
h0=np.zeros((2*N,2*N),complex);S=h0.copy();k=h0.copy()
for p,i in idx.items():
    a=slice(2*i,2*i+2);h0[a,a]=-2*sz
    for j in range(3):
        r=list(p);r[j]=(r[j]+1)%shape[j];c=slice(2*idx[tuple(r)],2*idx[tuple(r)]+2)
        T=hops[j]*np.exp(1j*np.pi/2*p[0]*(j==1));h0[a,c]=T;h0[c,a]=T.conj().T
        if j==2:S[a,c]=I2;k[a,c]=1j*T;k[c,a]=k[a,c].conj().T
Fz=(S-S.conj().T)/(2j);B=Fz@h0
norm2=lambda X:float(np.vdot(X,X).real/N)
inner=lambda X,Y:float(np.vdot(X,Y).real/N)
assert norm2(h0@B-B@h0)<1e-24
assert norm2(B-B.conj().T)<1e-24
assert abs(norm2(B)-25/4)<1e-12
assert abs(inner(k,B)-2)<1e-12
assert abs(norm2(k)-1)<1e-12
site_diag=sum(np.linalg.norm(B[2*i:2*i+2,2*i:2*i+2])**2 for i in range(N))/N
assert site_diag<1e-24
# Directly sum commutator squares for every individual site projection.
site_comm=0.
for i in range(N):
    P=np.zeros(2*N);P[2*i:2*i+2]=1
    site_comm+=norm2((P[:,None]-P[None,:])*B)
assert abs(site_comm-25/2)<1e-12
rng=np.random.default_rng(20261213);checks=[]
for s in (.25,1.,4.,66.,128.):
    h=h0+np.diag(np.repeat(s*rng.normal(size=N),2));E,U=eigh(h);K=U.conj().T@k@U
    gaps=E[:,None]-E[None,:];Cnorm=norm2(h@B-B@h)
    for b in (.25*s,s,2*s):
        Q=float(np.sum(abs(K)**2*b*b/(b*b+gaps*gaps))/N)
        lo=inner(k,B)**2/(norm2(B)+Cnorm/(b*b))
        assert Q>=lo-1e-11,(s,b,Q,lo)
        checks.append(dict(s=s,b=b,Q_sample=Q,variational_sample_lower=lo))
result=dict(seed=20261213,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
    counts=counts,independent_counts_match=True,pi_lower=float(pi_lower),G_upper=float(Gupper),
    G_bound=3.278,weighted_row_ratios=list(map(float,ratios)),block_upper=R,
    contraction_eighth_power_upper=float(beta),theta_upper=.991,
    approximate_threshold=float((2**.75*(2**(-.75/2)*gamma((1-.75)/2)/np.sqrt(np.pi))*R**(1/8))**(4/3)),
    periodic_model=dict(shape=shape,orbitals=2*N,k_norm2=norm2(k),B_norm2=norm2(B),overlap=inner(k,B),site_commutator_sum=site_comm),
    finite_sample_checks=checks,scope='Exact counts and rational inequalities; finite matrix checks are not a thermodynamic limit or a dc proof.')
(ROOT/'data/r30_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ('counts','finite_sample_checks')},indent=2));print('finite sample inequalities:',len(checks))
