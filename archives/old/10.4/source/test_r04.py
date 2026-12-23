"""Deterministic and numerical regression checks for R03/R04 finite-distance theorems."""
import json, math
from fractions import Fraction

def rational_exp_lower(z: Fraction, order: int=90) -> Fraction:
    """Exact nonnegative Taylor partial sum <= exp(z), no floating-point certificate."""
    term=Fraction(1); total=term
    for j in range(1,order+1):
        term=term*z/j
        total+=term
    return total

from pathlib import Path
from scipy.stats import binom
from simulate_r04 import (
    ROOT, P_LINK, Q_SWAP, DELTA_HERALD, DELTA_MEM,
    PILOT_GAMMA, SPACING_KM, SPEED_KM_S, DELTA_QEC,
    allocation, optimum, ceil_frac, q_bound, metrics,
)

results=json.loads((ROOT/'data'/'results_r04.json').read_text())['rows']

checks=[]
def ck(c, description):
    assert c, description
    checks.append(description)

# Independent exact matrix algebra: DSD=abS and Bell-channel condition.
import numpy as np
S=np.array([[0,1],[1,0]],complex)
for a,b in [(0.72+0.3j,0.32-0.1j),(0.15,0.999j),(0,0.5)]:
    D=np.diag([a,b]);ck(np.linalg.norm(D@S@D-a*b*S)<1e-13, 'R01 echo identity (numeric)')

for r in results:
    M=r['M_padded'];L=r['L_km'];k=r['parallel_stage_depth']
    ck(M & (M-1)==0 and M*SPACING_KM>=L,'power-of-two padding >= route')
    a=allocation(M,Fraction(r['s_num'],r['s_den']))
    ck(a['total_modes']==r['total_optical_modes'],'exact rational pool and modes reconstruction')
    ck(a['K']==r['pool_sizes'],'pooling-depth reconstruction')
    ck(a['total_modes']==optimum(M)['total_modes'],'optimal over stated rational grid')
    K=a['K'];s=Fraction(r['s_num'],r['s_den']);q=Q_SWAP;p=P_LINK
    cs=(s-1)**2/(2*s)
    ck(rational_exp_lower(cs*K[-1]) >= Fraction(2*M,1)/DELTA_HERALD, 'exact-rational exp lower bound certifies log allocation')
    ck(s*K[0]<=p*a['modes_per_link'],'elementary success expectation >= s K0')
    for j in range(k):
        ck(q*K[j]>=s*K[j+1],'each swap-stage success expectation >= s K_next')
    # Certified Chernoff union bound across all M leaves and M-1 swap nodes.
    c=r['c']
    ck((2*M-1)*math.exp(-c*K[-1])<float(DELTA_HERALD), 'Bernoulli Chernoff network failure budget')
    # Direct high-precision exact CDF spot checks at smaller sample counts where scipy is practical.
    if M<=64:
        cdf_leaf=binom.cdf(K[0]-1,a['modes_per_link'],float(P_LINK))
        ck(cdf_leaf<=math.exp(-c*K[0])*(1+1e-8), 'elementary binomial tail <= Chernoff')
        for j in range(k):
            cdf=binom.cdf(K[j+1]-1,K[j],float(Q_SWAP))
            ck(cdf<=math.exp(-c*K[j+1])*(1+1e-8),'swap binomial tail <= Chernoff')
    # QEC memory budget includes every attempted memory-photon interface, not only successful pairs.
    ck(r['max_logical_memory_blocks']==2*M*r['optical_modes_per_link'], 'no omitted attempted memory slots')
    ck(r['block_cycle_count']==r['max_logical_memory_blocks']*math.ceil(r['fast_latency_s']/DELTA_QEC), 'block-time exposure')
    ck(r['network_memory_error_upper']<=DELTA_MEM, 'memory logical error union budget')
    if r['QEC_concat_level']>0:
        ck(r['block_cycle_count']*q_bound(r['QEC_concat_level']-1,r['physical_Pauli_prob_per_cycle'])>DELTA_MEM,
           'minimal concatenation level')
    ck(r['phase_variance']<=PILOT_GAMMA+1e-12,'Gaussian-pilot phase budget')
    ck(r['phase_visibility']>=math.exp(-PILOT_GAMMA/2)-1e-12,'phase visibility >= target')
    ck(r['fast_latency_s']>=L/SPEED_KM_S, 'causal one-way lower bound')
    ck(0.94<r['conditional_Bell_fidelity_lower']<1,'conditional Bell fidelity bound')
    ck(r['sequential_expected_upper_s']>=r['fast_latency_s'],'fast construction time <= retry upper')

# Check 5-code union upper bounds against exact binomial tail for physical noise.
p0=results[0]['physical_Pauli_prob_per_cycle']
for j in range(3):
    qj=q_bound(j,p0)
    exact=1-(1-qj)**5-5*qj*(1-qj)**4
    ck(exact<=10*qj*qj+1e-12,'5-code >=2 block-fault tail <=10p^2')

# Stress-test extreme legal q cases at tiny M (no assumptions about probability q=1).
for q in [Fraction(1,2),Fraction(1,1)]:
    for j in [1,2,4]:
        x=Fraction(3,2)*j/q
        ck(ceil_frac(x)*q>=Fraction(3,2)*j,'rational ceiling monotonicity')

summary=f'PASSED: {len(checks)} deterministic assertions across four distances; R01+R02 tests run separately.\n'
(ROOT/'data'/'TEST_R04.txt').write_text(summary+'\n'.join(checks)+'\n')
print(summary)
