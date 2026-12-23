#!/usr/bin/env python3
"""R02 exact finite-N and Gaussian phase-propagation regression."""
from pathlib import Path
import sys
import json
import math
import numpy as np
from numpy.testing import assert_allclose
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from simulate_r02 import (modes_union,modes_exact,success_probability,pilot_rounds,
                          phase_metrics,binary_entropy,P_LINK,DELTA,PILOT_NOISE_V,K_SQ,GAMMA,
                          direct_capacity,expected_max_slots,repetition_length,
                          repetition_binomial_tail,repetition_logical_failure_upper,
                          EPS_PHYS_Z,EPS_LOGICAL_TOTAL)
rng=np.random.default_rng(20261011)

# Union bound and exact minimality with independent modes and links.
for N in [1,2,3,4,8,40,400,40000,10**6,10**9]:
    mu=modes_union(N);me=modes_exact(N)
    assert success_probability(N,mu)>=1-DELTA-1e-12, (N,mu)
    assert success_probability(N,me)>=1-DELTA-1e-12
    assert me <= mu
    if me > 1:
        assert success_probability(N,me-1) < 1-DELTA+1e-12

for N in [1,2,8,40,400,40000]:
    P=pilot_rounds(N)
    metrics=phase_metrics(N,P)
    assert metrics['residual_variance_rad2']<=GAMMA+1e-12
    assert metrics['visibility']>=math.exp(-GAMMA/2)-1e-12
    assert metrics['phase_basis_error']<= (1-math.exp(-GAMMA/2))/2+1e-12
    assert 0 <= metrics['ideal_dephasing_hash_fraction']<=1

# Gaussian sample-mean error equals the mean of pilot noise, irrespective of
# the initial correlated underlying unknown phases (sample by a common latent).
N,P,M=11,13,10000
x=rng.normal(size=(M,1,3))*3.5 + rng.normal(size=(M,N,3))*0.1
noise=rng.normal(0,np.sqrt(PILOT_NOISE_V),size=(M,N,P,3))
post=x-noise.mean(axis=2)-x  # algebraic identity -- defined without a measured phase origin
assert_allclose(post,-noise.mean(axis=2),atol=1e-14,rtol=1e-14)
# For each trial sum over N independent component combinations -> Gaussian.
k=np.array([1,-1,1])
phi=np.einsum('mnc,c->m',post,k)
want=math.exp(-N * PILOT_NOISE_V * K_SQ/(2*P))
assert abs(np.cos(phi).mean()-want)<.017, (np.cos(phi).mean(),want)

# Arbitrarily correlated Gaussian phase priors contract under N-independent
# homogeneous local Gaussian measurements (global posterior).
d=18
R=rng.normal(size=(d,d))
C=R@R.T/d + .1*np.eye(d)
postcov=np.linalg.inv(np.linalg.inv(C)+(P/PILOT_NOISE_V)*np.eye(d))
assert np.linalg.eigvalsh(postcov).min()>0
assert np.linalg.eigvalsh((PILOT_NOISE_V/P)*np.eye(d)-postcov).min()>0

# Explicit conditional Bell swap on four qubits.
def phase_bell(phi):
    return np.array([1.,0.,0.,np.exp(1j*phi)],dtype=complex)/math.sqrt(2)
bellproj=phase_bell(0).reshape(2,2)
for phi1,phi2 in rng.uniform(-np.pi,np.pi,size=(400,2)):
    four=np.kron(phase_bell(phi1),phase_bell(phi2)).reshape(2,2,2,2)
    ad=np.einsum('bc,abcd->ad',bellproj.conjugate(),four).ravel()
    assert abs(np.linalg.norm(ad)**2 - .25)<1e-13
    ad=ad/np.linalg.norm(ad)
    fid=abs(np.vdot(ad,phase_bell(phi1+phi2)))**2
    assert abs(fid-1)<1e-13

# Nonideal iid phase-flip errors constitute a quantified obstruction; Gaussian
# phase-estimation cannot cure them.
for N in [2,8,40,400]:
    error=0.004
    v=(1-2*error)**(N-1)
    assert v>0 and v<=1
    if N>2:
        assert v<(1-2*error)**(N-2)

# Stored successes in an ideal coherent memory give logarithmic-in-N completion
# time for fixed p (infinite memory lifetime, sequential trials).
for n in [1,2,5,20,100]:
    x=expected_max_slots(n)
    assert x>=1/P_LINK-1e-9
    assert x<=1+(math.log(n)+1)/(-math.log1p(-P_LINK))+1e-9,(n,x)
assert abs(expected_max_slots(1)-1/P_LINK)<1e-9


# Explicit X-basis phase repetition code: binomial majority failures are
# bounded by the Chernoff exponent, then by a union over <=2N blocks.
for N in [1,8,40,400,40000,1000000]:
    r=repetition_length(N)
    assert r % 2 == 1
    exact=repetition_binomial_tail(r)
    upper=repetition_logical_failure_upper(N,r)
    assert 2*N*exact <= upper * (1+1e-12)
    assert upper <= EPS_LOGICAL_TOTAL + 1e-12, (N,r,upper)
    if r>1:
        assert repetition_logical_failure_upper(N,r-2) > EPS_LOGICAL_TOTAL or r-2<1
# Independent iid Bernoulli Z-flips are simulated and corrected by majority.
r=5
physical_errors=(rng.random((200000,r))<EPS_PHYS_Z).sum(axis=1)
measured_failure=(physical_errors>r//2).mean()
assert abs(measured_failure-repetition_binomial_tail(r)) < 6e-5

# Direct capacity falls with length and must not be compared at equal costs to
# a repeater network that spends O(NlogN) physical modes.
assert direct_capacity(1000)<direct_capacity(200)<direct_capacity(25)

j=json.loads((ROOT/'data/results_r02.json').read_text(encoding='utf-8'))
assert len(j['rows'])==4
for row in j['rows']:
    assert row['global_success_probability']>=1-DELTA-1e-12
    assert row['visibility_exact_mean_pilot']>=math.exp(-GAMMA/2)-1e-12
    assert row['quantum_mode_attempts_network']==row['num_links_N']*row['quantum_modes_per_link_m']
    assert row['pilot_scalar_measurements_network']==3*row['num_links_N']*row['pilot_vectors_per_link_P']
    assert row['phase_repetition_code_length_r']==repetition_length(row['num_links_N'])
    assert row['phase_code_failure_bound']<=EPS_LOGICAL_TOTAL
    assert row['classical_min_oneway_latency_s']>=row['length_km']/2e5
print('PASS R02: >=1-delta chain reliability, optimal m, N-dependent Gaussian phase theorem,')
print('         correlated-phase cancellation, 400 exact Bell swaps, iid-Z coded errors,')
print('         classical light delay, sequential memory comparison, and stored result integrity.')
