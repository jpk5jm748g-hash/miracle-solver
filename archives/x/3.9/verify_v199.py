#!/usr/bin/env python3
"""V199 finite-matrix and Hamiltonian structural regression checks.
Not an integration of the high-order Gibbs moments or proof of infrared limits.
"""
from fractions import Fraction as F
import random, math, json
from pathlib import Path
import mpmath as mp
mp.mp.dps=70
rng=random.Random(199)
counts={}
def check(key, value):
    if not value: raise AssertionError(key)
    counts[key]=counts.get(key,0)+1

def moments(b,n):
    v=[F(1)]+[F(0)]*len(b); out=[v[0]]
    for _ in range(n):
        w=[F(0)]*len(v)
        for i,bi in enumerate(b):
            w[i]+=bi*v[i+1]; w[i+1]+=bi*v[i]
        v=w; out.append(v[0])
    return out

def cf(b,r):
    v=1/r
    for a in reversed(b): v=1/(r+a*a*v)
    return v

for _ in range(60):
    m=rng.randrange(4,13)
    b=[F(rng.randint(1,9),rng.randint(1,9)) for i in range(m)]
    full=moments(b,2*m+8)
    r=F(rng.randint(1,9),rng.randint(1,9))
    a=r*cf(b,r)
    I=1/a-1
    for k in range(1,m):
        cut=moments(b[:k],2*m+8)
        for j,(x,y) in enumerate(zip(full,cut)):
            if j<=2*k+1: check('matched_jacobi_moments',x==y)
            if j%2==0: check('positive_even_walk_domination',0<=y<=x)
            else: check('odd_moments_vanish',y==0 and x==0)
        a_k=r*cf(b[:k],r); I_k=1/a_k-1
        floor=r*r/(r*r+b[0]**2)
        check('second_moment_jensen_floor',a>=floor and a_k>=floor)
        check('inverse_lipschitz_bound',abs(I-I_k)<=abs(a-a_k)/floor**2)
        check('alternating_fraction_parity',I_k<=I if k%2==0 else I_k>=I)

# High-precision numerical regression of conformal depth prescription.
# The bound is checked analytically in the manuscript; these are not interval tests.
for _ in range(100):
    s=mp.mpf(rng.randint(1,20))/4; r=mp.mpf(rng.randint(1,15))/2
    M=mp.mpf(rng.randint(2,30)); eta=mp.mpf(rng.randint(1,10))/100
    S=mp.log(4/eta)/r; x=mp.pi*S/(4*s)
    K=max(1,int(mp.ceil(mp.exp(2*x)*mp.log(4*M/eta)/2)))
    rhs=2*M*mp.exp(-(2*K+2)*mp.exp(-2*x))+2*mp.exp(-r*S)
    check('explicit_depth_numerical_bound',rhs<=eta*(1+mp.mpf('1e-60')))

# Exact polynomial-series composition with artanh(z), rescaled to t=artanh z.
# Compare chain-rule identity d/dz F(artanh z) = F'(artanh z)/(1-z^2).
def mul(a,b,R):
    out=[F(0)]*(R+1)
    for i,x in enumerate(a[:R+1]):
        for j,y in enumerate(b[:R+1-i]):out[i+j]+=x*y
    return out

def compose(a,z,R):
    out=[F(0)]*(R+1); powz=[F(1)]+[F(0)]*R
    for x in a[:R+1]:
        for i in range(R+1):out[i]+=x*powz[i]
        powz=mul(powz,z,R)
    return out

for _ in range(80):
    R=rng.randint(4,12)
    a=[F(rng.randint(-7,7),rng.randint(1,8)) for _ in range(R+1)]
    z=[F(0) if j==0 or j%2==0 else F(1,j) for j in range(R+1)]
    g=compose(a,z,R)
    lhs=mul([F(1),F(0),F(-1)],[(j+1)*g[j+1] for j in range(R)],R-1)
    rhs=compose([(j+1)*a[j+1] for j in range(R)],z,R-1)
    for j in range(R):check('artanh_coefficient_chain_rule',lhs[j]==rhs[j])

# Exact weighted Gibbs polynomial scaling and local continuity on the
# original torus and reflection-twisted lattice (unit parameters).
for Y in ('T','M'):
    for N in range(3,6):
        V=N**3
        sites=[(i,a,c) for i in range(N) for a in range(N) for c in range(N)]
        def step(x,d):
            i,a,c=x
            if d==0:return ((i+1)%N,(-a)%N if Y=='M' and i==N-1 else a,c)
            if d==1:return(i,(a+1)%N,c)
            return(i,a,(c+1)%N)
        edges=[(x,step(x,d)) for x in sites for d in range(3)]
        for _ in range(5):
            p={x:F(rng.randint(-5,5),3) for x in sites}
            q={x:F(rng.randint(-5,5),3) for x in sites}
            beta={x:F(rng.randint(1,7),3) for x in sites}
            phi={x:F(rng.randint(-6,6),4) for x in sites}
            e2={x:(p[x]**2+q[x]**2)/2 for x in sites};e4={x:F(0) for x in sites}
            pdot={x:-q[x] for x in sites}
            for x,y in edges:
                d=q[y]-q[x]; w=d+d**3
                e2[x]+=d*d/4;e2[y]+=d*d/4
                e4[x]+=d**4/8;e4[y]+=d**4/8
                pdot[x]+=w;pdot[y]-=w
            edot={x:p[x]*pdot[x]+q[x]*p[x] for x in sites}
            div={x:F(0) for x in sites}
            for x,y in edges:
                d=q[y]-q[x]; w=d+d**3
                db=w*(p[y]-p[x])/2
                edot[x]+=db; edot[y]+=db
                j=-(p[x]+p[y])*w/2
                div[x]+=j;div[y]-=j
            H=sum(e2.values())+sum(e4.values())
            B2=sum(beta[x]*e2[x] for x in sites);B4=sum(beta[x]*e4[x] for x in sites)
            B=B2+B4
            for x in sites:check('site_energy_continuity',edot[x]+div[x]==0)
            check('global_energy_conservation',sum(edot.values())==0)
            check('initial_gibbs_positive_lower_bound',B>=min(beta.values())*H)
            check('weighted_quadratic_quartic_scaling',4*B2+16*B4>=4*B)
            check('empirical_energy_bound',abs(sum(phi[x]*(e2[x]+e4[x]) for x in sites)/V)<=max(map(abs,phi.values()))*H/V)
            check('weighted_continuity',sum(phi[x]*edot[x] for x in sites)==-sum(phi[x]*div[x] for x in sites))

# Exact regulator interpolation inequality on finite positive inverse moments.
for _ in range(100):
    n=rng.randint(1,60); r0=F(1,n+1); r1=F(1,n); r=(r0+r1)/2
    freqs=[F(rng.randint(-6,6),5) for i in range(8)]
    weights=[F(rng.randint(1,10),20) for i in range(8)]
    def inv(s):return sum(w/(s*s+x*x) for w,x in zip(weights,freqs))
    check('regulator_squeeze',r0*inv(r1)<=r*inv(r)<=r1*inv(r0))

result={'version':'V199','status':'PASS','counts':counts,'total':sum(counts.values()),'exact_rational_checks':sum(v for k,v in counts.items() if 'numerical' not in k),'high_precision_numeric_checks':counts['explicit_depth_numerical_bound'],'limitations':['Finite synthetic Jacobi matrices and exact finite-graph polynomial identities only.','No actual high-order cutoff Gibbs integration, no certified trajectory ensemble on the diffusive clock, no infrared or hydrodynamic convergence proof.','Transcendental depth checks are high-precision numerical regression, not interval certification.']}
Path(__file__).with_name('V199_VERIFICATION.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
