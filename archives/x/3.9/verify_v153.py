"""V153 exact exponent and abstract positive-spectrum checks.
No sampling/integration of the physical interacting quartic Hamiltonian.
Prior V90-V92 dynamical locality/comparison estimates are independently assumed as
previously established input and are NOT verified by this script.
"""
from fractions import Fraction as F
import json
import numpy as np

checks=[]

for A,s in [(F(2),F(1,4)),(F(5,2),F(1,2)),(F(3),F(5,4)),(F(4),F(2))]:
    checks.append((f'covariance_A_{A}_s_{s}', A>F(3,2) and s>0 and A-s>F(3,2)))
    # Negative seam-comparison exponential exponent dominates the positive:
    # [N/log^(s+1/2)]/[N/log^(A-1)] = log^(A-s-3/2).
    checks.append((f'seam_exponent_{A}_{s}', A-s-F(3,2)>0))
    checks.append((f'cone_exponent_{A}_{s}', A-s-1>0))

for B,A in [(F(2),F(7,4)),(F(11,5),F(19,10)),(F(3),F(7,4))]:
    checks.append((f'normalized_Abel_B_{B}_A_{A}', B>F(3,2) and A>F(3,2) and A<B))

for B,A in [(F(3),F(7,4)),(F(13,4),F(2)),(F(4),F(9,4))]:
    checks.append((f'unnormalized_periodic_B_{B}_A_{A}', B>F(5,2) and A>F(3,2) and B-A>1))

# Sanity check the existing exact nonnegative Fejer / origin-window kernel
# on abstract positive measures, not actual Gibbs current spectra.
rng=np.random.default_rng(153)
max_atom_violation=0.
max_window_violation=0.
for _ in range(240):
    t=float(rng.uniform(0.1,100.))
    omega=np.r_[0.0,rng.normal(size=128)*float(rng.uniform(0.02,8))]
    weight=rng.uniform(size=len(omega))
    weight/=weight.sum()
    x=omega*t/2
    sinc=np.sinc(x/np.pi)
    helfand_mean=float(np.dot(weight,sinc*sinc))
    origin_mass=float(weight[0])
    window_mass=float(sum(weight[np.abs(omega)<=np.pi/t]))
    atom_violation=max(0., origin_mass-helfand_mean)
    window_violation=max(0., window_mass-np.pi**2/4*helfand_mean)
    max_atom_violation=max(max_atom_violation,atom_violation)
    max_window_violation=max(max_window_violation,window_violation)
    checks.append((f'positive_spectral_abstract_{_}',atom_violation<=2e-14 and window_violation<=2e-14))

assert all(ok for _,ok in checks)
output={
 'checks_passed':len(checks),
 'checks_failed':sum(not ok for _,ok in checks),
 'max_atom_kernel_violation':max_atom_violation,
 'max_origin_window_kernel_violation':max_window_violation,
 'example_parameters':{'periodic_and_reflected_A':2.,'reflected_s':0.25,'normalized_B':2.,'unnormalized_periodic_B':3.},
 'independent_claim':'Exact algebraic exponent windows and positive-measure Fejer kernel checks only',
 'physical_dynamical_estimates_verified_by_script':False,
 'inherited_mathematical_inputs':'V90-V92 and V148 spatial localization + V101 near-ballistic V90 endpoint',
 'full_fixed_g_transport_closed':False,
 'hydrodynamic_fourier_closed':False,
}
print(json.dumps(output,indent=2))
with open('V153_VERIFICATION.json','w') as f: json.dump(output,f,indent=2)
