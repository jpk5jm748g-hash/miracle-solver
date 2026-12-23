#!/usr/bin/env python3
"""R12: Exact finite-deadline renewal rewards and cutoff optimality.

All analytic identities are derived in source/r12_early_restart.tex.
Fraction tests are *exact rational*; the Bell-entropy numerics are floats.
MC is a separate statistical sanity test, not a proof.
"""
from __future__ import annotations
import csv
import json
import math
from fractions import Fraction
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / 'figures'
RES = ROOT / 'results'
FIG.mkdir(parents=True, exist_ok=True)
RES.mkdir(parents=True, exist_ok=True)

CHECKS = 0
MAX_RELERR = 0.0

def check(condition: bool, msg: str) -> None:
    global CHECKS
    if not condition:
        raise AssertionError(msg)
    CHECKS += 1

def exact_case(qa: Fraction, qb: Fraction, K: int):
    """Independent first-arrival-geometric and Markov-event decompositions."""
    a, b = 1-qa, 1-qb
    s = 1-a*b
    pk_form = 1 - (qa*b**(K+1)+qb*a**(K+1))/s
    lk_form = (1 + qa*b*(1-b**K)/qb + qb*a*(1-a**K)/qa)/s
    # Direct sum over mutually exclusive 'simultaneous/one link first' events.
    pk_sum = (qa*qb + qa*b*sum(qb*b**(d-1) for d in range(1,K+1))
               +qb*a*sum(qa*a**(d-1) for d in range(1,K+1)))/s
    # Independent Markov recursion for expected #slots before first link heralds.
    lk_markov = (1 + qa*b*sum(b**j for j in range(K))
                   +qb*a*sum(a**j for j in range(K)))/s
    check(pk_form==pk_sum, f'exact success mismatch {qa} {qb} K={K}')
    check(lk_form==lk_markov, f'exact holding-time mismatch {qa} {qb} K={K}')
    check(0 < pk_form <= 1 and lk_form > 0, 'domain')
    dcoeff = qa*qb/s
    weight = [dcoeff if d==0 else dcoeff*(a**d+b**d) for d in range(K+1)]
    check(sum(weight)==pk_form, 'deadline-success total')
    if K<16:
        deltaP = qa*qb*(a**(K+1)+b**(K+1))/s
        deltaL = (qa*b**(K+1)+qb*a**(K+1))/s
        pk2 = 1 - (qa*b**(K+2)+qb*a**(K+2))/s
        lk2 = (1 + qa*b*(1-b**(K+1))/qb + qb*a*(1-a**(K+1))/qa)/s
        check(pk2 - pk_form == deltaP, 'exact P increment')
        check(lk2 - lk_form == deltaL, 'exact L increment')
    return pk_form, lk_form

for a1 in [Fraction(1,5),Fraction(2,5),Fraction(3,4),Fraction(1,1)]:
    for b1 in [Fraction(1,6),Fraction(1,3),Fraction(5,6),Fraction(1,1)]:
        for k in range(19):
            exact_case(a1,b1,k)



# Exact first-passage generating-function check, including Markov tail bound.
# Reconstructed independently by discrete convolution of episode laws.
def test_pgf_fraction(qa: Fraction, qb: Fraction, K: int, N: int=24):
    a,b=1-qa,1-qb;s=1-a*b
    cc=qa*qb
    C=qa*b**(K+1)+qb*a**(K+1)
    P,L=exact_case(qa,qb,K)
    H=1+sum(a**d+b**d for d in range(1,K+1))
    Hp=sum(d*(a**d+b**d) for d in range(1,K+1))
    S1=cc*H/s
    F1=C/s
    check(S1==P and F1==1-P,'PGF normalization')
    Sprime=cc/s*(H/s+Hp)
    Fprime=C/s*((K+1)+a*b/s)
    check(Sprime+Fprime==L,'exact PGF mean derivative')
    check((Sprime+Fprime)/P==L/P,'exact total-restart waiting time')
    success=[Fraction(0)]*(N+1)
    failed=[Fraction(0)]*(N+1)
    for n in range(1,N+1):
        success[n]=cc*(a*b)**(n-1)
        for d in range(1,min(K,n-1)+1):
            success[n]+=cc*(a**d+b**d)*(a*b)**(n-d-1)
        if n>=K+1:
            failed[n]=C*(a*b)**(n-K-1)
    out=[Fraction(0)]*(N+1)
    for n in range(1,N+1):
        out[n]=success[n]+sum(failed[j]*out[n-j] for j in range(1,n))
    total=sum(out)
    check(Fraction(0)<total<=1,'PGF truncated distribution')
    z=Fraction(10001,10000)
    Sz=cc*z/(1-a*b*z)*(1+sum((a**d+b**d)*z**d for d in range(1,K+1)))
    Fz=C*z**(K+1)/(1-a*b*z)
    check(a*b*z<1 and Fz<1,'valid exponential moment')
    Psi=Sz/(1-Fz)
    check(1-total<=z**(-N-1)*Psi, 'certified PGF tail inequality')
    # Lower-order coefficients of full PGF agree with explicit renewal convolution.
    total_Z=sum(out[n]*z**n for n in range(1,N+1))
    check(total_Z <= Psi,'PGF nonnegative tail')

for qa,qb in [(Fraction(1,2),Fraction(1,3)),
              (Fraction(2,5),Fraction(3,4)),
              (Fraction(1,5),Fraction(1,5))]:
    for k in range(7):
        test_pgf_fraction(qa,qb,k)


def w_d(d: int, gd: float, go_tau: float):
    v = math.exp(-gd*d-go_tau)
    if v <= 0:
        return 0.0
    if v >= 1:
        return 1.0
    p=(1+v)*0.5
    q=(1-v)*0.5
    # all terms remain nonnegative; avoids catastrophic error at v~1.
    return 1.0 + p*math.log2(p)+q*math.log2(q)

def cutoff(K:int, qa:float=.2, qb:float=.2, delta:float=.001,
           tau:float=.0004, gd:float=.2, go_tau:float=.032):
    a,b=1-qa,1-qb;s=1-a*b
    p=1-(qa*b**(K+1)+qb*a**(K+1))/s
    ell=(1+qa*b*(1-b**K)/qb+qb*a*(1-a**K)/qa)/s
    coeff=qa*qb/s
    reward=coeff*w_d(0,gd,go_tau)
    for d in range(1,K+1):
        reward+=coeff*(a**d+b**d)*w_d(d,gd,go_tau)
    denom=delta*ell+tau*p
    return reward/denom,p,ell,reward,denom

def marginal(K:int,qa:float=.2,qb:float=.2,delta:float=.001,
             tau:float=.0004,gd:float=.2,go_tau:float=.032):
    a,b=1-qa,1-qb
    d=K+1
    aw,bw=a**d,b**d
    if aw+bw==0:
        return None
    rho=(bw/qb+aw/qa)/(aw+bw)
    return w_d(d,gd,go_tau)/(tau+delta*rho)

def certified_maximum(qa:float,qb:float,delta:float,tau:float,gd:float,go_tau:float):
    if gd<=0:
        return None
    # Monotonic marginal rates imply first non-improving step is globally optimal.
    for K in range(20000):
        value=cutoff(K,qa,qb,delta,tau,gd,go_tau)[0]
        mg=marginal(K,qa,qb,delta,tau,gd,go_tau)
        if mg is None or mg<=value:
            return K,value,mg
    raise AssertionError('Could not find finite optimal cutoff within test range')

cases=[]
for qa,qb in [(0.2,0.2),(0.1,0.5),(0.65,0.2),(0.85,0.04),(0.25,0.7)]:
    for gd in [.01,.05,.1,.2,.4,.8,1.5]:
        K,rate,marg=certified_maximum(qa,qb,.001,.0004,gd,.032)
        # Independently compare against all K in [0, max(K+25, 125)].
        x=[cutoff(k,qa,qb,.001,.0004,gd,.032)[0]
           for k in range(max(K+25,125))]
        check(all(rate >= v-1e-11 for v in x),f'global optimum failed: {qa,qb,gd} {K}')
        # analytic one-sided switch criterion with geometric shape.
        if K>=1:
            check(marginal(K-1,qa,qb,.001,.0004,gd,.032)>=
                  cutoff(K-1,qa,qb,.001,.0004,gd,.032)[0]-1e-11,
                  'pre-opt threshold inequality')
        if marg is not None:
            check(marg<=rate+1e-11,'post-opt threshold inequality')
        cases.append({'q_a':qa,'q_b':qb,'gamma_delta':gd,
                      'optimal_K':K,'rate_ebits_s':rate,
                      'no_restart_ebits_s':cutoff(550,qa,qb,.001,.0004,gd,.032)[0]})

# Independent direct Monte Carlo of restarted episodes (stochastic check only).
rng=np.random.default_rng(20261120)
N=600000
qa,qb=.2,.2
gd=.2
K=2
Ta=rng.geometric(qa,N)
Tb=rng.geometric(qb,N)
D=np.abs(Ta-Tb)
S=D<=K
m=np.minimum(Ta,Tb)
episode_len=m+np.minimum(D,K)
ws=np.array([w_d(int(d),gd,.032) for d in range(K+1)])
reward=ws[np.minimum(D,K)]*S
sim_rate=reward.mean()/(.001*episode_len.mean()+.0004*S.mean())
exact_rate,p,ell,rs,den=cutoff(K)
# Delta method: 6-sigma bound from bounded-size iid observed reward-time variable.
X=reward-exact_rate*(.001*episode_len+.0004*S)
std_X=float(X.std(ddof=1)/np.sqrt(N))
se=std_X/den
check(abs(sim_rate-exact_rate)<7*se,'Monte Carlo 7-sigma tolerance')

# R11 no-cutoff comparison and exact mean limit.
qA,qB=.2,.2;a,b=1-qA,1-qB;s=1-a*b
l_infty=1/qA+1/qB-1/s
p550, l550 = cutoff(550)[1:3]
check(abs(l550-l_infty)<2e-13 and abs(p550-1)<2e-13,'R11 endpoint consistency')
no_restart=cutoff(550)[0]
maxK, maximum, _ = certified_maximum(.2,.2,.001,.0004,.2,.032)
check(maxK==2,'numerical reference optimum K=2')
check(maximum>no_restart,'strict improvement over R11 wait-infinite')

# Exact Bell yield is decreasing in the age; R12 envelope monotonicity.
for qa,qb in [(0.2,0.2),(0.1,0.9),(0.9,0.1),(0.6,0.25)]:
    ms=[marginal(k,qa,qb,gd=.02) for k in range(40)]
    check(all(ms[i+1] <=ms[i]+1e-12 for i in range(len(ms)-1)), 'marginal monotonicity')

# Plot I: cutoff-specific achievable rate (uses exact expressions, not simulation).
fig,ax=plt.subplots(figsize=(7.0,3.8))
for gdval in [.05,.1,.2,.4]:
    vals=[cutoff(K,gd=gdval)[0] for K in range(31)]
    ax.plot(range(31),vals,marker='o',markersize=2,linewidth=1.35,
            label=rf'$\Gamma\Delta={gdval:g}$')
ax.set_xlabel('memory cutoff K (additional attempted slots)')
ax.set_ylabel('achievable distillable rate (ebit/s)')
ax.set_title('Exact rate under early reset: two independent q=0.2 links')
ax.legend(frameon=False,ncol=2,fontsize=8)
ax.grid(alpha=.24)
fig.tight_layout()
for ext in ('png','pdf'):
    fig.savefig(FIG/f'r12_cutoff_rates.{ext}',dpi=175)
plt.close(fig)

# Plot II: optimum cutoff vs phase diffusion.
fig,ax=plt.subplots(figsize=(7.0,3.7))
gamma_grid=np.geomspace(.01,2,110)
ks=[certified_maximum(.2,.2,.001,.0004,float(g),.032)[0] for g in gamma_grid]
ax.step(gamma_grid,ks,where='post')
ax.set_xscale('log')
ax.set_xlabel(r'per-slot memory phase loss $\Gamma\Delta$')
ax.set_ylabel('exact optimal integer cutoff $K_*$')
ax.set_title('Globally optimal deadline in the fixed early-reset policy family')
ax.grid(alpha=.24)
fig.tight_layout()
for ext in ('png','pdf'):
    fig.savefig(FIG/f'r12_optimal_cutoff.{ext}',dpi=175)
plt.close(fig)

# Plot III: episode ledger distinguishes acceptance and duration.
fig,ax=plt.subplots(figsize=(7.0,3.7))
kk=range(26)
ps=[cutoff(k)[1] for k in kk]
cycle=[(cutoff(k)[2]*.001+cutoff(k)[1]*.0004)/cutoff(k)[1]*1e3 for k in kk]
ax.plot(kk,ps,label='episode success probability')
ax2=ax.twinx()
ax2.plot(kk,cycle,linestyle='--',label='time per delivered state')
ax.set_ylim(0,1.04)
ax.set_xlabel('memory cutoff K')
ax.set_ylabel('successful episodes / total episodes')
ax2.set_ylabel('mean seconds per success (ms)')
ax.set_title('Early-reset success and time ledger, qA=qB=0.2')
ax.grid(alpha=.24)
fig.tight_layout()
for ext in ('png','pdf'):
    fig.savefig(FIG/f'r12_renewal_ledger.{ext}',dpi=175)
plt.close(fig)

with open(RES/'r12_optimal_cutoffs.csv','w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(cases[0]))
    writer.writeheader();writer.writerows(cases)
summary={
    'status':'PASS',
    'date_kst':'2026-11-20',
    'r12_independent_check_count':CHECKS,
    'reference':{'q_a':.2,'q_b':.2,'slot_seconds':.001,'post_success_latency_seconds':.0004,
                 'gamma_delta':.2,'post_success_phase_exponent':.032,
                 'certified_optimal_cutoff_K':maxK,
                 'optimal_rate_ebits_per_second':maximum,
                 'no_restart_rate_ebits_per_second':no_restart,
                 'gain_factor':maximum/no_restart,
                 'episode_success_probability':p,
                 'episode_mean_slots':ell,
                 'mc_rate_ebits_per_second':sim_rate,
                 'mc_standard_error':se,
                 'mc_episode_count':N},
    'certification_type':'Exact rational combinatorial identities plus analytical monotonicity; numerical evaluation uses IEEE floating point; MC is statistical only',
    'all_previous_programs_reexecuted':False
}
(RES/'r12_verification.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
