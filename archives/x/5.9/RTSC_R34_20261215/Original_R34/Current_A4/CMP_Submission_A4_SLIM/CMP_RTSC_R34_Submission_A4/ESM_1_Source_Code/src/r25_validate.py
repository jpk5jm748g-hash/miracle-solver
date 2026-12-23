#!/usr/bin/env python3
"""Independent finite-matrix checks of R25 semigroup-MGF and Gibbs relative entropy.
Finite matrices are only cross-checks, not the proof of infinite Fock bounds.
"""
import math,json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.constants import Boltzmann,elementary_charge
ROOT=Path(__file__).resolve().parent.parent
kBT=Boltzmann*300/elementary_charge
beta=1/kBT
omega=.3;g=.32;t=.504;u=.086
h_e=np.array([[0.,-t],[-t,u]])
L=32
b=np.diag(np.sqrt(np.arange(1,L,dtype=float)),1)
n=np.diag(np.arange(L,dtype=float))
A=np.diag([0.,g])
H=np.kron(h_e,np.eye(L))+np.kron(np.eye(2),omega*n)+np.kron(A,b+b.T)
E,V=eigh(H,check_finite=False)
weights=np.exp(-beta*(E-E.min())); Z=float(weights.sum());F=E.min()-kBT*math.log(Z)
Ndiag=np.tile(np.arange(L),2)
# rho_nn = sum_j |v_nj|^2 exp(-beta Ej)/Z
rho_diag=np.abs(V)**2 @ (weights/Z)
mgfdata=[]
for z in [1.1,1.3,1.7,2.0]:
    exact=float(np.sum(rho_diag*z**Ndiag))
    q=math.exp(-beta*omega)
    ce=t
    htrial=0.
    alpha2=(g/omega)**2
    C=(2*math.exp(beta*(ce+htrial+g*g/omega)) * ((1-q)/(1-q*z)) *
      math.exp(alpha2*(z-1)*(1-q)/(1-q*z)))
    assert exact<=C*(1+1e-12)
    mgfdata.append({'z':z,'finite_matrix_Gibbs_moment':exact,'infinite_comparison_upper':C})
mm=4
idkeep=np.array([e*L+i for e in range(2) for i in range(mm)])
Hm=H[np.ix_(idkeep,idkeep)]
em,vm=eigh(Hm,check_finite=False)
wm=np.exp(-beta*(em-em.min()));Zm=float(wm.sum());Fm=em.min()-kBT*math.log(Zm)
assert Fm>=F-1e-11
# relative entropy identity computed two ways, without assuming commuting density matrices
rho_m=vm@np.diag(wm/Zm)@vm.T
entropy_m= -float(sum(p*math.log(p) for p in wm/Zm if p>0))
E_m=float(np.trace(rho_m@Hm))
D_indirect= -entropy_m+beta*E_m+math.log(Z)+(-beta*E.min()) # since Zfull=e^-beta Emin * sum weights
D_identity=beta*(Fm-F)
assert abs(D_indirect-D_identity)<1e-8,(D_indirect,D_identity)
result={'finite_matrix_dim':len(E),'full_number_cutoff_per_oscillator':L,'test_boson_threshold':mm,
 'full_matrix_thermal_free_eV':F,'projected_Gibbs_free_eV':Fm,
 'relative_entropy_from_definition':D_indirect,'beta_F_difference':D_identity,
 'difference_in_eV':Fm-F,'mgf_examples':mgfdata,
 'scope':'Numerical 2-electron-level + one oscillator test only. Full analytic theorem is separate.'}
(ROOT/'results/r25_validation.json').write_text(json.dumps(result,indent=2))
print('R25_POSITIVE_SEMIGROUP_MGF_AND_RELATIVE_ENTROPY_CHECK_PASS',Fm-F,D_identity)
