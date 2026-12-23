#!/usr/bin/env python3
"""Independent numerical/symbolic verification of R53 channel bounds; not a device test."""
import json, math
from pathlib import Path
import numpy as np

alpha=0.05; d=64; target=0.01; remaining=0.001989581471048681
c=(target*target)/(8*d)
eps_joint=2*c-c*c
n_joint=math.ceil(math.log(alpha/d)/math.log1p(-eps_joint))
read_fail=remaining/2
n_read_each=math.ceil(math.log(alpha/d)/math.log1p(-read_fail))
n_read_shared=math.ceil(math.log(alpha)/math.log1p(-read_fail))
assert n_read_each*d==460096 and n_read_shared==3010
assert 2*math.sqrt(2*d*(1-math.sqrt(1-eps_joint))) <= target*(1+1e-8)
assert (1-eps_joint)**n_joint <= alpha/d
assert (1-eps_joint)**(n_joint-1)>alpha/d

# Exact block calculation for arbitrary correlated confusion (not assumed iid).
rng=np.random.default_rng(20261014)
max_err=0.0
for _ in range(200):
    d0=4
    C=rng.dirichlet(np.linspace(0.1,2.,d0), size=d0).T
    expected=2*max(1-C[s,s] for s in range(d0))
    for _ in range(3):
        p=rng.dirichlet(np.ones(d0))
        norm=sum(p[s]*sum(abs(C[t,s]-(1 if t==s else 0)) for t in range(d0)) for s in range(d0))
        max_err=max(max_err,norm-expected)
        assert norm<=expected+1e-12
    assert abs(expected-max(2*(1-C[s,s]) for s in range(d0)))<1e-12

# Stinespring bound cross-check by explicit random CPTP instruments and entangled inputs.
max_ratio=0.
for _ in range(70):
    m=3
    K=[np.diag((np.arange(m)==s).astype(float)).astype(complex)
       + .025*(rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))) for s in range(m)]
    S=sum(k.conj().T@k for k in K)
    e,V=np.linalg.eigh(S)
    invS=(V*(e**(-.5)))@V.conj().T
    K=[k@invS for k in K]
    assert np.linalg.norm(sum(k.conj().T@k for k in K)-np.eye(m))<1e-10
    q=[float(abs(K[s][s,s])**2) for s in range(m)]
    bound=min(2,2*math.sqrt(2*sum(1-math.sqrt(max(0,min(1,x))) for x in q)))
    for _ in range(6):
        psi=rng.normal(size=m*m)+1j*rng.normal(size=m*m)
        psi/=np.linalg.norm(psi)
        psi=psi.reshape((m,m))
        delta=0.
        for s,k in enumerate(K):
            cur=k@psi
            ideal=np.zeros((m,m),dtype=complex); ideal[s,:]=psi[s,:]
            block=np.outer(cur.ravel(),cur.ravel().conj())-np.outer(ideal.ravel(),ideal.ravel().conj())
            delta+=float(np.sum(abs(np.linalg.eigvalsh(block))))
        assert delta<=bound+1e-9,(delta,bound)
        if bound>0:max_ratio=max(max_ratio,delta/bound)

# Exact disturbance counterexample: correct label, orthogonal data output.
D=4
correct_label=np.eye(D,dtype=int)
wrong_output={s:(s+1)%D for s in range(D)}
assert all(wrong_output[s]!=s for s in range(D))

result={
 'title':'R53 instrument certificate - numerical audit',
 'date':'2026-10-14 (KST)',
 'source_dimension':d,'diamond_norm_target_unhalved':target,
 'uniform_joint_failure_sufficient_upper':eps_joint,
 'uniform_joint_success_sufficient_lower':1-eps_joint,
 'joint_zero_failure_confidence':0.95,
 'joint_zero_failure_trials_per_syndrome':n_joint,
 'joint_zero_failure_trials_total':n_joint*d,
 'R51_conditional_remaining_budget':remaining,
 'readout_failure_fraction_max_each_column_if_all_remainder_to_readout':read_fail,
 'correlated_readout_zero_failure_trials_per_syndrome':n_read_each,
 'correlated_readout_zero_failure_trials_total':n_read_each*d,
 'correlated_readout_zero_failure_trials_under_exact_covariance':n_read_shared,
 'normalized_Choi_trace_norm_sufficient_threshold':target/d,
 'max_ratio_random_entangled_probe_to_basis_certificate_bound':max_ratio,
 'random_instrument_and_confusion_checks':'PASS',
 'real_hardware_certified':False,
 'caveats':['all joint-return tests are assumed stationary Bernoulli within syndrome preparation','test applies to 64-dimensional six-qubit code and trusted joint-return verification','full physical Hilbert input requires a preparation/leakage bound','no actual device observations or material response supplied']
}
Path(__file__).with_name('verification_11.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(result,indent=2,ensure_ascii=False))
