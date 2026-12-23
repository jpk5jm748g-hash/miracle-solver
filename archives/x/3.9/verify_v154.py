"""V154 mechanical checks: block-symmetrized matrix inequalities and exponent ranges.

These checks are NOT a simulation/proof of deterministic Hamiltonian mixing,
Drude mass disappearance, positive DC conductivity, or Fourier hydrodynamics.
"""
from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
from scipy.linalg import expm

root=Path(__file__).resolve().parent
rng=np.random.default_rng(154)
count=0
max_scaled_block_bound_excess=0.0
max_unweighted_factorial_bound_excess=0.0
max_row_bound_excess=0.0

def check(expr, info):
    global count
    if not bool(expr):
        raise AssertionError(info)
    count+=1

# The exact tangent generator comes from a positive edge stiffness
# matrix K=nu^2 I + sum_e k_e (e_i-e_j)(e_i-e_j)^T.
# We compare the exact constant-Hessian flow with our time-ordered bound.
for n in range(2,9):
    for trial in range(12):
        nu2=float(rng.uniform(.02,4))
        K=nu2*np.eye(n)
        for i in range(n):
            j=(i+1)%n
            if i < j or (i == n-1 and n>2):
                alpha=float(rng.uniform(.01,12))
                v=np.zeros(n);v[i]=1;v[j]=-1
                K+=alpha*np.outer(v,v)
        lam=float(np.max(np.sum(np.abs(K), axis=1)))
        s=math.sqrt(max(1.0,lam))
        A=np.block([[np.zeros((n,n)),np.eye(n)],[-K,np.zeros((n,n))]])
        S=np.diag([s]*n+[1.0]*n)
        At=S@A@np.linalg.inv(S)
        # For every site block, sum of spectral norms of other blocks <=2s.
        site_blocks=[]
        for i in range(n):
            row=[]
            for j in range(n):
                mat=At[np.ix_([i,n+i],[j,n+j])]
                row.append(float(np.linalg.norm(mat,ord=2)))
            site_blocks.append(row)
        maxrow=max(sum(row) for row in site_blocks)
        max_row_bound_excess=max(max_row_bound_excess,maxrow-2*s)
        check(maxrow<=2*s+1e-9,('site row norm',n,trial,maxrow,s))

        # Test weighted propagator against e^(2 s e^a t), and
        # factorial site distances against P(t) on actual oscillator dynamics.
        # Use distance in graph constructed by nonzero K_ij entries.
        dist=np.full((n,n),np.inf)
        np.fill_diagonal(dist,0)
        for i in range(n):
            for j in range(n):
                if i!=j and abs(K[i,j])>1e-10: dist[i,j]=1
        for k in range(n):
            for i in range(n):
                for j in range(n):
                    dist[i,j]=min(dist[i,j],dist[i,k]+dist[k,j])
        for t in [0.01, 0.10, 0.35]:
            P=expm(A*t)
            Pt=S@P@np.linalg.inv(S)
            for a in [0.0, 0.15, 0.5]:
                bound=math.exp(2*s*math.exp(a)*t)
                for i in range(n):
                    lhs=sum(math.exp(a*dist[i,j])*np.linalg.norm(Pt[np.ix_([i,n+i],[j,n+j])],ord=2) for j in range(n))
                    max_scaled_block_bound_excess=max(max_scaled_block_bound_excess,lhs-bound)
                    check(lhs<=bound+1e-8,('weighted propagator',n,trial,t,a,i,lhs,bound))
            for i in range(n):
                for j in range(n):
                    d=int(dist[i,j]);z=2*s*t
                    rhs=s*math.exp(z)*(z**d)/math.factorial(d)
                    lhs=np.linalg.norm(P[np.ix_([i,n+i],[j,n+j])],ord=2)
                    max_unweighted_factorial_bound_excess=max(max_unweighted_factorial_bound_excess,lhs-rhs)
                    check(lhs<=rhs+1e-8,('factorial propagator',n,trial,t,i,j,lhs,rhs))

# Noncommuting piecewise-constant Hessians (time ordering, no modal diagonalization).
for n in range(2,7):
    for trial in range(6):
        matrices=[]
        for _ in range(3):
            K=.3*np.eye(n)
            for i in range(n-1):
                v=np.zeros(n);v[i]=1;v[i+1]=-1
                K+=float(rng.uniform(.01,9))*np.outer(v,v)
            matrices.append(K)
        lam=max(float(np.max(np.sum(np.abs(K),axis=1))) for K in matrices)
        s=math.sqrt(max(1,lam))
        S=np.diag([s]*n+[1.]*n)
        total_t=.18
        P=np.eye(2*n)
        for K in matrices:
            A=np.block([[np.zeros((n,n)),np.eye(n)],[-K,np.zeros((n,n))]])
            P=expm((total_t/3)*A)@P
        Pt=S@P@np.linalg.inv(S)
        for a in [0.,.25,.5]:
            for i in range(n):
                lhs=sum(math.exp(a*abs(i-j))*np.linalg.norm(Pt[np.ix_([i,n+i],[j,n+j])],ord=2) for j in range(n))
                rhs=math.exp(2*s*math.exp(a)*total_t)
                check(lhs<=rhs+1e-8,('noncommuting K(t)',n,trial,a,i,lhs,rhs))

# V101 improved logarithmic contact: gamma > 1/2 and p in (1/2,gamma).
for delta in np.arange(0,1.,.1):
    for gamma in np.arange(.525,1.5,.025):
        p=(.5+gamma)/2
        check(.5<p<gamma,('local horizon p',delta,gamma))
        check(1-2*gamma<0,('contact error power',delta,gamma))
        check(gamma-p>0,('Abel cutoff tail',delta,gamma))

# Exponent statements tested across discrete parameter samples.
for A in np.arange(1.025,3.501,0.025):
    A=round(float(A),6)
    check(A-.5>.5,('periodic exponent',A))
    for fract in [.10,.25,.5,.75,.9]:
        r=(A-1)*fract
        check(A-.5>r+.5,('reflected exponent',A,r))
        check(A-.5>r,('light cone separation',A,r))

for B in np.arange(1.025,4.001,0.025):
    B=round(float(B),6)
    A=(1+B)/2
    check(1<A<B,('normalized Abel choice',B,A))
    if B>2.00001:
        A=(1+B-1)/2
        check(1<A<B-1,('unnormalized Abel choice',B,A))
        check(B-A>1,('unnormalized tail exponent',B,A))

out={
    'check_count': count,
    'failed':0,
    'numerical_max_row_sum_excess':round(max_row_bound_excess,14),
    'numerical_max_weighted_prop_excess':round(max_scaled_block_bound_excess,14),
    'numerical_max_factorial_prop_excess':round(max_unweighted_factorial_bound_excess,14),
    'verified_logic':'Exact 2x2 block symmetrization algebra on SPD graph Hessians, including noncommuting time-dependent pieces; four-tool character and covariance exponents checked on finite grids; analytical proofs are in V154_ADDITION.tex',
    'proof_requires_inherited_V90_V91_V92_V148':True,
    'physical_mixing_simulated':False,
    'drude_zero_proved':False,
    'positive_dc_proved':False,
    'fourier_diffusive_pde_proved':False
}
(root/'V154_VERIFICATION.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(out,indent=2))
