"""Local arithmetic/regression only. No external professional solver invoked here."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json, math, pathlib, random

# All probability laws on three candidate sites on a quarter-probability grid.
# A graph has two required ports, both with nonempty neighborhoods.
def comps(n,k):
    if k==1: yield (n,);return
    for x in range(n+1):
        for tail in comps(n-x,k-1):yield (x,)+tail

def failed(B,graph):
    return not any(a!=b and not (B>>a&1) and not(B>>b&1) for a in graph[0] for b in graph[1])

def solve(A,b):
    a=[list(map(F,row))+[F(z)] for row,z in zip(A,b)];n=len(a)
    for i in range(n):
        p=next((j for j in range(i,n) if a[j][i]),None)
        if p is None:return None
        a[i],a[p]=a[p],a[i];pivot=a[i][i];a[i]=[x/pivot for x in a[i]]
        for j in range(n):
            if i!=j:
                z=a[j][i];a[j]=[u-z*v for u,v in zip(a[j],a[i])]
    return [row[-1] for row in a]

def max_packing(W,q):
    n=len(W)
    if not n:return F(0)
    A=[[1]*n]+[[int(w>>i&1) for w in W] for i in range(3)]+[[-int(j==i) for j in range(n)] for i in range(n)]
    b=[F(1)]+list(q)+[F(0)]*n;best=F(0)
    for ix in combinations(range(len(A)),n):
        z=solve([A[i] for i in ix],[b[i] for i in ix])
        if z is not None and all(sum(a*x for a,x in zip(row,z))<=rhs for row,rhs in zip(A,b)):
            best=max(best,sum(z))
    return best

laws=[]
for p in comps(4,8):
    q=tuple(F(sum(p[B] for B in range(8) if B>>i&1),4) for i in range(3))
    laws.append((p,q))
checks=0;exact=0;graphs=0
sets=[tuple(i for i in range(3) if m>>i&1) for m in range(1,8)]
for g in product(sets,repeat=2):
    ff=[B for B in range(8) if failed(B,g)]
    W=[B for B in ff if not any(A!=B and A&B==A for A in ff)]
    d={}
    for p,q in laws:
        v=F(sum(p[B] for B in ff),4);d[q]=max(d.get(q,F(0)),v)
    for q,v in d.items():
        bound=max_packing(W,q);assert bound>=v;checks+=1;exact+=bound==v
    graphs+=1
# A grid law need not attain the full continuous LP optimum. Each inequality is exact.
# explicit 4-site nontrivial overlapping graph: primal and dual match.
q=F(1,100); W=[{0,1},{0,2,3},{1,2,3}];z=[q/2]*3;w=[F(1,2)]*3+[F(0)]
assert all(sum(z[j] for j,S in enumerate(W) if i in S)<=q for i in range(4))
assert all(sum(w[i] for i in S)>=1 for S in W)
assert sum(z)==q*sum(w)==F(3,200)
# exact marginal-only tile threshold and explicit law
T,m,n=100,107,100;r=m-n+1;M=T*m
assert F(M)*F(1,100)/r>1
q99=F(1,100)*r/M
assert 1-F(M)*q99/r==F(99,100)
# Verify central differences including worst-sign perturbations for a rational polynomial.
# f(x)=1+2x+3x^2+4x^3+5x^4; exact f'=2 f''=6.
def f(x):return 1+2*x+3*x*x+4*x**3+5*x**4
fd=0
for j in range(1,13):
    h=F(j,100);eps=F(1,10**6);M3=24+120*h;M4=120
    for em,e0,ep in product([-eps,eps],repeat=3):
        dm=(f(h)+ep-f(-h)-em)/(2*h);cm=(f(h)+ep-2*(f(0)+e0)+f(-h)+em)/h**2
        assert abs(dm-2)<=M3*h*h/6+eps/h
        assert abs(cm-6)<=M4*h*h/12+4*eps/h**2;fd+=1
# Exact bosonic survival via full symmetric tensor vs permanent of Gram.
def perm(A):return sum(math.prod(A[i][p[i]] for i in range(len(A))) for p in permutations(range(len(A))))
rng=random.Random(20261201);boson=0
for n in [2,3]:
    for _ in range(40):
        S=[[F(rng.randint(-3,3),3*n) for j in range(n)] for i in range(n)]
        # Frobenius norm <= 1 implies contraction. Matrix real, no phase assumption in theorem.
        assert sum(x*x for row in S for x in row)<=1
        G=[[sum(S[k][i]*S[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        norm=F(0)
        for ix in product(range(n),repeat=n):
            amp=sum(math.prod(S[ix[k]][p[k]] for k in range(n)) for p in permutations(range(n)))
            norm+=amp*amp/math.factorial(n)
        assert 0<=norm<=1 and norm==perm(G);boson+=1
# Numerical diagnostic for spectral-transport inequality, local Python quadrature only.
from scipy.integrate import quad
phonons=0;maxviol=0.
for _ in range(60):
    masses=[rng.uniform(.05,.4) for _ in range(3)];a=[rng.uniform(.1,3) for _ in masses];b=[max(0,x+rng.uniform(-.3,.3)) for x in a]
    ga=rng.uniform(.4,3);gb=ga+rng.uniform(-.2,.2)
    def I(g,omegas):return quad(lambda t:math.exp(-t-2*sum(w*(1-math.cos(x*t/g)) for w,x in zip(masses,omegas))),0,35,epsabs=2e-10,limit=300)[0]
    cost=sum(w*abs(x-y) for w,x,y in zip(masses,a,b));m1=sum(w*y for w,y in zip(masses,b));bound=min(1,2*cost/ga+2*m1*abs(1/ga-1/gb));diff=abs(I(ga,a)-I(gb,b))
    maxviol=max(maxviol,diff-bound);assert diff<=bound+1e-8;phonons+=1
result={'graphs':graphs,'quarter_grid_probability_laws':len(laws),'marginal_groups_checked':checks,'grid_attains_packing':exact,'four_site_worst_failure':'3/200','tile_q99':str(q99),'finite_difference_exact_cases':fd,'boson_exact_cases':boson,'phonon_transport_numerical_cases':phonons,'max_observed_transport_violation':maxviol,'scope':'Exact rational finite regression except stated SciPy diagnostic; no professional external solver.'}
print(json.dumps(result,indent=2));pathlib.Path(__file__).with_name('r05_local_checks.json').write_text(json.dumps(result,indent=2)+'\n')
