#!/usr/bin/env python3
"""Exact rational checks of R03; standard library only, no external solver."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
import math, json, sys, platform

def ln_small(x,n=36):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    v=2*sum((z**(2*k+1)/F(2*k+1) for k in range(n)),F(0))
    return v,v+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def ln(x):
    x=F(x); assert x>0
    if x<1:
        l,h=ln(1/x); return -h,-l
    k=0
    while x>2: x/=2; k+=1
    l,h=ln_small(x); a,b=ln_small(F(2))
    return l+k*a,h+k*b

def scale(I,x):
    x=F(x); return tuple(sorted((I[0]*x,I[1]*x)))
def add(A,B):return A[0]+B[0],A[1]+B[1]
def sub(A,B):return add(A,scale(B,-1))
def divpos(A,B):
    assert A[0]>=0 and B[0]>0
    return A[0]/B[1], A[1]/B[0]
def disp(I,digits=12):
    m=10**digits
    lo=(I[0]*m).__floor__(); hi=(I[1]*m).__ceil__()
    def fmt(q): return ('-' if q<0 else '')+str(abs(q)//m)+'.'+str(abs(q)%m).zfill(digits)
    return [fmt(lo),fmt(hi)]
# Rational Boltzmann weights for K=atanh(1/10), energy integer J=1.
L=2; coords=list(product(range(L),repeat=3)); ix={x:i for i,x in enumerate(coords)}; N=len(coords)
edges=sorted({tuple(sorted((i,ix[tuple((x[k]+(k==a))%L for k in range(3))]))) for i,x in enumerate(coords) for a in range(3)})
M=len(edges); A=[i for i,x in enumerate(coords) if sum(x)%2==0]; B=[i for i in range(N) if i not in A]
adj=[[k if i==j else j for j,k in edges if i in (j,k)] for i in range(N)]
sp=lambda z,i:1-2*((z>>i)&1)
energy=lambda z:sum(sp(z,i)*sp(z,j) for i,j in edges)
E=[energy(z) for z in range(2**N)]; hist=Counter(E); mask=sum(1<<i for i in A)
assert all(E[z^mask]==-E[z] for z in range(2**N))
assert all(hist[e]==hist[-e] for e in hist)
r=F(9,11); wm=[r**((M-e)//2) for e in E]; wp=[r**((M+e)//2) for e in E]; Z=sum(wm); assert Z==sum(wp)
U=sum(e*w for e,w in zip(E,wm))/Z; assert U>=F(M,10)
# Exact heat-bath conditional flips at positive beta.
checks=0
for z in range(2**N):
    for i in range(N):
        zp=z^(1<<i); delta=E[zp]-E[z]; assert delta%2==0
        ratio=r**(delta//2); f=ratio/(1+ratio); rev=1/(1+ratio)
        assert wp[z]*f==wp[zp]*rev
        checks+=1
# Exact Dobrushin single-neighbour influence using all local fields (degree 6).
maxinfluence=F(0)
for h in range(-5,6,2):
    prob=lambda x: r**x/(1+r**x)
    maxinfluence=max(maxinfluence,abs(prob(h+1)-prob(h-1)))
assert maxinfluence<=F(1,10)
# Exact finite ladder swap on all basis states; no wraparound.
def gate(z,m,i):
    a=sp(z,i)*sum(sp(z,j) for j in adj[i]); mp=m+a
    return (z^(1<<i),mp) if 0<=mp<=2*M else (z,m)
gatechecks=0
for i in A:
    for z in range(2**N):
        for m in range(2*M+1):
            zp,mp=gate(z,m,i)
            assert E[zp]+2*mp==E[z]+2*m and gate(zp,mp,i)==(z,m)
            gatechecks+=1
out=Counter(); avg=F(0)
for z0 in range(2**N):
    z,m=z0,M
    for i in A: z,m=gate(z,m,i)
    assert z==z0^mask and m==M+E[z0]
    assert wp[z]==wm[z0]
    out[m]+=wm[z0]/Z; avg+=2*(m-M)*wm[z0]/Z
    for i in reversed(A):z,m=gate(z,m,i)
    assert (z,m)==(z0,M)
assert avg==2*U and sum(out.values())==1 and len(out)<=M+1
# Exact entropy bounds for small lattice and marginal free-energy gain.
K=scale(ln(F(11,9)),F(1,2)); Sb=(F(0),F(0))
for p in out.values(): Sb=add(Sb,scale(ln(p),-p))
loss=divpos(Sb,scale(K,2*U)); assert loss[0]>1
# Rigorous thermodynamic-size design margins with degree 6, L=64.
Lbig=64; Nb=Lbig**3; Mb=3*Nb; alpha=F(3,5); gap=1-alpha
lossbig=divpos(ln(Mb+1),scale(K,F(Mb,5)))
eta= sub((F(1),F(1)),lossbig)
# Lower-tail exponent at target energy M J/20, tilt from K to K1=atanh(1/20).
K1=scale(ln(F(21,19)),F(1,2)); lc=scale(ln(F(100,99)),F(1,2)); lc1=scale(ln(F(400,399)),F(1,2))
exponent=sub(sub(lc,lc1),scale(sub(K,K1),F(1,20))); exponent=scale(exponent,Mb)
life=scale(ln(40),F(5,2))
assert eta[0]>F(999,1000) and exponent[0]>900 and life[1]<10
# Conservative stochastic gate error q=1e-4. Wider battery support, 2M+1.
q=F(1,10000); eta_fault=sub((1-q/F(1,10),)*2,divpos(ln(2*Mb+1),scale(K,F(Mb,5))))
assert eta_fault[0]>F(998,1000)
# Exact battery-resource accounting for a full restoration: the forward/reverse permutation is identity.
results={'environment':{'python':sys.version,'platform':platform.platform()},'small_torus':{'N':N,'M':M,'energy_histogram':dict(sorted(hist.items())),'exact_mean_energy_over_J':str(U),'mean_energy_over_J_decimal':float(U),'exact_work_over_J':str(avg),'detailed_balance_checks':checks,'gate_involution_and_energy_checks':gatechecks,'complete_forward_reverse_checks':2**N,'battery_entropy_nats':disp(Sb),'marginal_exergy_recovery_ratio':disp(sub((F(1),F(1)),loss))},'large_torus':{'L':Lbig,'N':Nb,'M':Mb,'K':disp(K),'alpha':str(alpha),'spectral_gap_over_Gamma_lower':str(gap),'lifetime_upper_Gamma_t':disp(life),'guaranteed_idle_Gamma_t_below':str(F(1,40)),'mean_work_over_J_lower':str(F(Mb,5)),'marginal_exergy_recovery_ratio_lower_enclosure':disp(eta),'failure_exponent_lower_bound_enclosure':disp(exponent),'fault_probability':str(q),'fault_tolerant_marginal_ratio_lower_enclosure':disp(eta_fault)},'notes':'All bounds use exact Fraction logarithm series and remainder, no floating point in assertions. Display-only float for small mean. Large-system bounds are analytic, not a 2^N simulation.'}
print(json.dumps(results,indent=2))
