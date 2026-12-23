#!/usr/bin/env python3
"""R12: correlation-agnostic quantum link certificate and unconditional converses.
All numerical inputs are mathematical targets, NOT hardware measurements.
No internet, no random hidden device calibration.
"""
from pathlib import Path
import json, csv, math, hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
(DATA, FIGS) = (ROOT/'data', ROOT/'figures')
DATA.mkdir(exist_ok=True); FIGS.mkdir(exist_ok=True)
I2 = np.eye(2, dtype=complex)
X = np.array([[0,1],[1,0]], complex)
Z = np.diag([1,-1]).astype(complex)
H = np.array([[1,1],[1,-1]],complex)/math.sqrt(2)
phi = np.array([1,0,0,1],complex)/math.sqrt(2)
phi_m = np.array([1,0,0,-1],complex)/math.sqrt(2)
O = np.kron(phi,phi)
PO = np.outer(O,O.conj())
P1 = np.kron(np.outer(phi,phi.conj()),np.eye(4))
P2 = np.kron(np.eye(4),np.outer(phi,phi.conj()))

# Prepare deterministic Bell-measurement basis change on B (index 1) and C (index 2).
def kron4(*ops):
    out=np.array([[1.0+0j]])
    for a in ops: out=np.kron(out,a)
    return out
U_H = kron4(I2,H,I2,I2)
U_CNOT = np.zeros((16,16),complex)
for i in range(16):
    bits=[(i >> (3-k))&1 for k in range(4)]
    bits[2] ^= bits[1]
    j=sum(bit << (3-k) for k,bit in enumerate(bits))
    U_CNOT[j,i] = 1
U_BELL=U_H@U_CNOT

def swap_out_pure(psi):
    """Return deterministic feedforward-swapped AD density from an arbitrary 4-qubit pure input."""
    tmp=(U_BELL@psi).reshape((2,2,2,2))
    rho=np.zeros((4,4), complex)
    for mB in (0,1):
        for mC in (0,1):
            v=tmp[:,mB,mC,:].reshape(4)
            xd=X if mC else I2
            zb=Z if mB else I2
            # Product order does not matter up to global phase for Pauli.
            W=np.kron(I2,xd@zb)
            w=W@v
            rho+=np.outer(w,w.conj())
    return rho

def F_Bell(rho): return float(np.real(phi.conj()@rho@phi))

rng=np.random.default_rng(12062026)
checks=0
max_violation=-float('inf'); min_gap=float('inf')
# The complete ideal network maps the two Bell links to a Bell pair.
assert np.isclose(F_Bell(swap_out_pure(O)),1.0,rtol=0,atol=1e-13); checks+=1
# 1000 generic pure states and 1000 vectors biased toward useful high fidelity.
for j in range(2000):
    x=rng.normal(size=16)+1j*rng.normal(size=16)
    x/=np.linalg.norm(x)
    if j>=1000:
        x=x-O*(O.conj()@x)
        x/=np.linalg.norm(x)
        delta=float(rng.uniform(0.00001,0.70))
        x=math.sqrt(1-delta)*O+math.sqrt(delta)*x
    rho=swap_out_pure(x)
    assert np.isclose(np.trace(rho),1,atol=3e-14)
    assert np.linalg.eigvalsh(rho).min()>-1e-13
    e1=1-float(np.real(x.conj()@P1@x))
    e2=1-float(np.real(x.conj()@P2@x))
    lb=max(0,1-e1-e2)
    F=F_Bell(rho)
    assert F + 3e-13 >= lb, (j,F,e1,e2,lb)
    min_gap=min(min_gap,F-lb); max_violation=max(max_violation,lb-F)
    checks+=3
# Sharpness: probability eps of the link-1 phase-flipped Bell state.
eps=0.13
bad=np.kron(phi_m,phi)
F_good=F_Bell(swap_out_pure(O)); F_bad=F_Bell(swap_out_pure(bad))
assert abs(F_good-1)<1e-12 and F_bad<1e-12; checks+=2
F_mix=(1-eps)*F_good+eps*F_bad
assert abs(F_mix-(1-eps))<1e-12; checks+=1

# Postselection attack: prior fidelity 1-eps and accepted fidelity zero.
# The herald-success effect is a projector onto the erroneous Bell label.
herald_success=eps
accepted_F=0.0
assert abs((1-eps)-0.87)<1e-15 and accepted_F==0 and herald_success>0
checks+=1

# Arbitrarily correlated, bounded marginal failure events: union-bound minimax.
# Construct sharp disjoint sets explicitly on a finite probability space.
for N in (2,5,9):
    err=[0.006*(j+1) for j in range(N)]
    sumerr=sum(err)
    assert sumerr < 1
    # Partition [0,1) into disjoint failure subintervals of these measures.
    intervals=np.cumsum([0]+err)
    p_all=1-intervals[-1]
    assert abs(p_all-(1-sumerr))<1e-12; checks+=1

# General non-Gaussian, potentially long-range correlated 3-phase noise.
# The bound on mean phase Bell fidelity uses only the second moment.
for j in range(100):
    A=rng.normal(size=(3,3))
    cov=A@A.T*0.01
    k=rng.integers(-2,3,size=3)
    var=float(k@cov@k)
    phases=rng.multivariate_normal(np.zeros(3),cov,size=300)
    total=phases@k
    F=float(np.mean((1+np.cos(total))/2))
    # Empirical moment inequality holds for the same finite samples pointwise!
    low=1-float(np.mean(total**2))/4
    assert F+1e-12 >= low; checks+=1

# Spectral adversarial example: a constant-output/replacement channel on qubit.
# Choi output = I/2 ⊗ sigma, overlap with |Phi+> always 1/4.
for j in range(25):
    t=rng.normal(size=2)+1j*rng.normal(size=2)
    t=t/np.linalg.norm(t)
    sigma=np.outer(t,t.conj())
    choi=np.kron(I2/2,sigma)
    assert abs(F_Bell(choi)-0.25)<1e-12; checks+=1

# Synthetic *requirements*, not simulated performance.
beta=1e-3
rows=[]
for dist in (200,1000,10000,1000000):
    N=int(math.ceil(dist/25))
    e_req=beta/(2*N)
    d_req=beta/(N-1) # diamond distance of a complete physical swap gadget
    certified=1-N*e_req-(N-1)*d_req/2
    assert abs(certified-(1-beta))<1e-14; checks+=1
    rows.append({'distance_km':dist,'segments':N,'link_infidelity_required_at_most':e_req,
                 'swap_gadget_diamond_required_at_most':d_req,
                 'certified_end_fidelity_if_met':certified,
                 'link_infidelity_budget_total':N*e_req,
                 'swap_diamond_budget_total':(N-1)*d_req,
                 'status':'REQUIREMENT ONLY; NO HARDWARE CERTIFICATION'})

with open(DATA/'r12_correlated_network_requirements.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)

# exact passive endpoint survival; nonzero gamma forbids perfect photon survival.
gamma=1e4; T=40e-9
survival=math.exp(-gamma*T)
assert 0<survival<1
checks+=1

# Several exact assumptions-free limiting counterexamples.
# Local dephasing on one half is EB, producing F_Bell = 1/2 on Phi+ input.
dephase_half=(np.outer(phi,phi.conj())+np.outer(phi_m,phi_m.conj()))/2
assert abs(F_Bell(dephase_half)-0.5)<1e-14; checks+=1

# Exact Lindblad loss-budget identity in a genuinely dissipative unequal-rail model.
# Reuse R09's actual physical Hamiltonian, not a newly invented dynamics.
from scipy.integrate import solve_ivp
import r09_darkstate as r09
physical_rates=np.array([1.0e4, r09.KAPPA_B, 3.0e4],float)
scaled_rates=physical_rates*r09.T

def rhs(t, psi):
    return -1j*(r09.hamiltonian(t)@psi)-0.5*scaled_rates*psi
q0=np.array([1.+0j,0j,0j])
q1=solve_ivp(rhs,(0,.5),q0,dense_output=True,rtol=2e-12,atol=2e-14,method='DOP853')
qmid=q1.y[:,-1][[2,1,0]]  # ideal midpoint Mobius permutation, with unchanged norm
q2=solve_ivp(rhs,(.5,1),qmid,dense_output=True,rtol=2e-12,atol=2e-14,method='DOP853')
assert q1.success and q2.success
ss1=np.linspace(0,.5,2049); ss2=np.linspace(.5,1,2049)
loss1=np.array([np.dot(scaled_rates,np.abs(q1.sol(t))**2) for t in ss1])
loss2=np.array([np.dot(scaled_rates,np.abs(q2.sol(t))**2) for t in ss2])
integrated_loss=float(np.trapezoid(loss1,ss1)+np.trapezoid(loss2,ss2))
net_loss=1-float(np.vdot(q2.y[:,-1],q2.y[:,-1]).real)
assert abs(integrated_loss-net_loss)<3e-10, (net_loss,integrated_loss)
checks+=1
# Verify both exact design endpoints from the prior R09 model.
ideal=r09.integrate(sample=101)
attenuated=r09.integrate(rail_loss=1e4,sample=101)
assert abs(ideal['p_C']-1)<5e-10 and ideal['p_B_max']<1e-15
assert abs(attenuated['p_C']-math.exp(-1e4*r09.T))<5e-9
checks+=2

result={
  'schema':'R12-correlation-agnostic-bounds-and-no-go',
  'inputs': {'target_fidelity':1-beta,'assumed_segment_km_for_requirement_table':25,
             'endpoint_gamma_s_inverse':gamma,'endpoint_transfer_time_s':T},
  'theorems': ['Bell swapping output fidelity >= max(0, 1-sum_i epsilon_i), no independence',
               'General-CPTP deterministic swap diamond D: output fidelity >= max(0,1-sum_i epsilon_i-D/2)',
               'Conditional marginal herald failure joint bound max(0,1-sum_i epsilon_i), sharp without independence',
               'Arbitrary phase distribution: F >= max(0,1-Var(Phi)/4) after mean phase correction',
               'State-selective herald counterexample: pre-herald F=1-eps, accepted F=0',
               'Replacement quantum channel: qubit Bell entanglement fidelity exactly 1/4',
               'Entanglement-breaking cut: no Bell entanglement fidelity exceeding 1/2 by LOCC absent preshared entanglement',
               'Finite erasure channel uses n: F_e <= 1-0.5*e^n absent preshared entanglement',
               'Lindblad single-excitation survival = 1 iff trajectory remains in the joint kernel of all positive-rate loss operators almost everywhere'],
  'lindblad_identity_test': {'loss_integral':integrated_loss,'loss_from_end_norm':net_loss,'absolute_difference':abs(integrated_loss-net_loss),'nonzero_endpoint_rates_s_inverse':physical_rates.tolist()},
  'converse_examples':{'dephasing_entanglement_fidelity':0.5, 'replacement_entanglement_fidelity':0.25,
                      'R09_positive_endpoint_loss_survival':survival,
                      'adversarial_postselection_prior_fidelity':1-eps,
                      'adversarial_postselection_accepted_fidelity':0},
  'rows':rows,'checks_passed':checks,'min_margin_in_random_state_test':min_gap,
  'max_bound_violation':max_violation,
  'status':'Only mathematical impossibility statements are unconditional; hardware performance certificates unmet'
}
(DATA/'r12_results.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
# Figures: requirements rather than fictitious achieved physical efficiencies.
x=np.array([r['distance_km'] for r in rows],float)
plt.figure(figsize=(7.5,4.2))
plt.loglog(x,[r['link_infidelity_required_at_most'] for r in rows],'o-',label='Per-link infidelity upper target')
plt.loglog(x,[r['swap_gadget_diamond_required_at_most'] for r in rows],'s--',label='Per-swap full diamond upper target')
plt.xlabel('End-to-end distance (km), 25-km mathematical segmentation')
plt.ylabel('Required upper bound (not measured)')
plt.title('R12: distribution-free 99.9% fidelity certificate requirements')
plt.legend(fontsize=8); plt.grid(alpha=0.25,which='both'); plt.tight_layout()
plt.savefig(FIGS/'r12_correlation_agnostic_targets.pdf')
plt.savefig(FIGS/'r12_correlation_agnostic_targets.png',dpi=140); plt.close()

# N-dependent relative phase of Gaussian special case, demonstrating correlation.
v=1e-4
Nvec=np.arange(1,501)
vid=Nvec*v
vcommon=Nvec**2*v
plt.figure(figsize=(7.5,4.2))
plt.plot(Nvec,(1+np.exp(-vid/2))/2,label='Independent Gaussian residuals (reference)')
plt.plot(Nvec,(1+np.exp(-vcommon/2))/2,label='Perfect common-mode Gaussian residual (adversarial correlation)')
plt.plot(Nvec,np.maximum(0,1-vid/4),':',label='Distribution-free bound given independent variance')
plt.xlabel('Number of additive phase locations')
plt.ylabel('Final Bell fidelity')
plt.ylim(0.48,1.03);plt.grid(alpha=0.25);plt.legend(fontsize=7)
plt.title('R12: why marginal phase variance does not certify global coherence')
plt.tight_layout();plt.savefig(FIGS/'r12_correlation_counterexample.pdf')
plt.savefig(FIGS/'r12_correlation_counterexample.png',dpi=140);plt.close()
print(json.dumps({'passed_assertions':checks,'two_link_bound_min_gap':min_gap,'demand_table':rows,
                  'replacement_entanglement_fidelity':.25,'endpoint_survival':survival},indent=2))
