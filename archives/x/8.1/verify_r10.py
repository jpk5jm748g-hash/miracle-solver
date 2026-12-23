"""Exact selector optimization + independently checked revival and coupler model.
Run: python verify_r10.py. Only simple local arithmetic, not a specialist solver.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json,math,itertools
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
BASE=Path(__file__).resolve().parent
A=F('0.98739365')*F('0.999'); N=10000; target=F(99,100)

def optimum(m,a,tau):
    r=1-a
    @lru_cache(None)
    def dp(s,n):
        assert 1<=s<=n
        if s==n: return 1-r**n,(n,)
        ans=[]
        for k in range(s):
            if 2*(s-k)>n-k:continue
            v,profile=dp(2*(s-k),n-k)
            ans.append((1-r**k+r**k*tau*v,(k,)+profile))
        return max(ans,key=lambda q:q[0])
    p,profile=dp(1,m)
    return p,tuple(d for d,k in enumerate(profile) for _ in range(k))

def tree_prob(depths,a,tau):
    return sum((a*(1-a)**i*tau**d for i,d in enumerate(sorted(depths))),F(0))

@lru_cache(None)
def profiles(m):
    if m==1:return {(0,)}
    return {tuple(sorted(d+1 for d in x+y)) for j in range(1,m) for x in profiles(j) for y in profiles(m-j)}

comparisons=0
for a,tau in itertools.product(map(F,['0.1','0.5','0.9','0.987','0.999']),map(F,['0.1','0.5','0.9','0.9999999','1'])):
    for m in range(1,11):
        p,ds=optimum(m,a,tau); assert p==tree_prob(ds,a,tau)
        assert p==max(tree_prob(d,a,tau) for d in profiles(m))
        assert sum((F(1,2**d) for d in ds),F(0))==1
        comparisons+=len(profiles(m))

def joint_atleast(p,target=target,n=N):
    return target.denominator*pow(p.numerator,n)>=target.numerator*pow(p.denominator,n)

def joint(p):return math.exp(N*math.log1p(-float(1-p))) if p else 0.
rows=[]
for tau in [F('0.99'),F('0.99999'),F('0.999999'),F('0.9999999'),F(1)]:
    for m in range(1,13):
        p,ds=optimum(m,A,tau)
        rows.append(dict(tau=float(tau),m=m,depths=ds,per_output=float(p),joint=joint(p)))
# Exact uniform 4-tree minimum for this specified tau, and all-size obstruction at tau=0.999999.
tau=F('0.9999999');p3,d3=optimum(3,A,tau);p4,d4=optimum(4,A,tau)
assert not joint_atleast(p3) and joint_atleast(p4)
assert all(not joint_atleast(optimum(m,A,tau)[0]) for m in [1,2])
tau0=F('0.999999');upper=max(A,tau0*(1-(1-A)**2),A*tau0+(1-A)*tau0**2)
assert not joint_atleast(upper)
# For fixed group size 4, exact priority comb vs balanced for test inputs.
comb=(1,2,3,3);balanced=(2,2,2,2)
assert d4==comb
Pcomb=tree_prob(comb,A,tau); Pbal=tree_prob(balanced,A,tau)
# Constant-JC simultaneous-revival parity obstruction, and constructed approximate CZ.
parity_checks=0
for m in range(1,201):
    for n in range(m+1,math.isqrt(2*m*m)+1):
        l2=2*m*m-n*n;l=math.isqrt(l2)
        if l*l==l2:
            assert (n+l)%2==0;parity_checks+=1
jc=[];err=0.
for k in range(2,51):
    m=k*(k+1);n=k*(k+2);l0=k*k-1;l=math.sqrt(l0*l0-1)
    assert 2*m*m-n*n==l0*l0-1 and (n+l0)%2==1
    t=math.pi*math.sqrt(n*n-m*m);delta=2*math.pi*l/t
    U=[]
    for b in [1,2]:
        h=np.array([[delta,math.sqrt(b)],[math.sqrt(b),0.]])
        u=expm(-1j*h*t);U.append(u)
        err=max(err,abs(u[0,1]),abs(u[1,0]))
    phase=U[1][0,0]/(U[0][0,0]*U[0][1,1]);eps=math.pi/(l0+l)
    err=max(err,abs(phase+np.exp(-1j*eps)))
    # Optimal zero-false pure-pointer success, ideal lossless operation.
    s=math.cos(eps/2)**2
    jc.append(dict(k=k,gT=t,detuning_over_g=delta,phase_error_rad=eps,ideal_s=s))
assert err<5e-10
# Conservative dissipative channel-distance budget for a specified dimensionless test.
# gamma/g and kappa/g are hypothetical, not device inputs.
for row in jc:
    row['trace_distance_bound']=min(1,max(2e-6,2e-6)*row['gT'])
    row['success_lower_at_ideal_povm']=max(0,row['ideal_s']-row['trace_distance_bound'])
# Robust minimax uniform lossless coupler (wavevectors in cycles/length).
# Sampled intervals are diagnostics, not verified full-wave enclosures.
co=json.loads((BASE/'github_raw_r10/r10-first-coupled-guide-raw/coupled.json').read_text())['rows']
intervals={'mesh_aperture':[r['delta_k'] for r in co if r['gap']==.16 and r['f']==1.35],
           'frequency_samples':[r['delta_k'] for r in co if r['res']==32 and r['aperture']==1.5 and r['gap']==.16],
           'gap_samples':[r['delta_k'] for r in co if r['res']==32 and r['aperture']==1.5 and r['f']==1.35]}
rob=[]
for name,values in intervals.items():
    lo,hi=min(values),max(values);L=1/(lo+hi);v=math.cos(math.pi/2*(hi-lo)/(hi+lo))**2
    assert abs(math.sin(math.pi*lo*L)**2-v)<1e-14 and abs(math.sin(math.pi*hi*L)**2-v)<1e-14
    rob.append(dict(scope=name,d_lo=lo,d_hi=hi,length=L,model_worst_transfer=v))
# Random first-lobe independent scalar numerical optimizations, and all-lobe sampling.
rng=np.random.default_rng(1010);opt_err=0;violation=0
for _ in range(100):
    lo=float(rng.uniform(.001,1));hi=lo*float(rng.uniform(1.001,4));L=1/(lo+hi);v=math.cos(math.pi/2*(hi-lo)/(hi+lo))**2
    def worst(L):
        if math.ceil(lo*L)<=math.floor(hi*L):return 0.
        return min(math.sin(math.pi*lo*L)**2,math.sin(math.pi*hi*L)**2)
    opt=minimize_scalar(lambda x:-worst(x),bounds=(1e-12,1/hi-1e-12),method='bounded',options={'xatol':1e-12})
    opt_err=max(opt_err,abs(-opt.fun-v))
    for x in rng.uniform(0,10/lo,200):violation=max(violation,worst(x)-v)
assert opt_err<1e-7 and violation<1e-12
out=dict(scope='model calculations, no physical device performance claim',readiness=str(A),dp_profile_comparisons=comparisons,selector_rows=rows,
         uniform_four_minimum_at_tau_0_9999999=True,comb_depths=d4,comb_joint=joint(Pcomb),balanced_joint=joint(Pbal),
         all_group_sizes_joint_upper_at_tau_0_999999=joint(upper),upper_exact=str(upper),
         jc_integer_parity_checks=parity_checks,jc_max_matrix_error=err,jc=jc,
         best_jc_test_lower=max(jc,key=lambda x:x['success_lower_at_ideal_povm']),
         coupler=rob,coupler_random_checks=100,coupler_opt_error=opt_err,coupler_observed_violation=violation)
(BASE/'r10_local_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ['selector_rows','jc']},indent=2))
