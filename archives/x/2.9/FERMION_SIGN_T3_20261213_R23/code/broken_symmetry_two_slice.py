"""Independent test of two-slice positivity without antiunitary symmetry."""
import importlib.util, pathlib, json, numpy as np
from scipy.linalg import expm
here=pathlib.Path(__file__).parent
spec=importlib.util.spec_from_file_location('verify',here/'kramers_soc_verify.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
rng=np.random.default_rng(20261119)
K=mod.make_kinetic((2,2))
# Zeeman and spin-dependent spatial disorder break Kramers and spin pairing.
for x in range(4):
    K[2*x,2*x]+=0.34 + .07*x
    K[2*x+1,2*x+1]-=0.22 + .05*x
K[0,6]+=.13j;K[6,0]-=.13j
T=np.kron(np.eye(4),mod.J2)
U=np.array([.8,.6,.7,.5]); beta=.73
S=[]
for M in (1,2):
    for _ in range(20):
        fields=rng.normal(size=(M,4))
        det,_=mod.det_weight(K,U,beta,M,fields)
        S.append([M,float(det.real),float(det.imag)])
H=[]
for _ in range(3):
    v=rng.normal(size=8)
    h=mod.hessian_fd(lambda z:mod.potential(K,U,beta,2,z),v)
    ev=np.linalg.eigvalsh(h)
    H.append([float(min(ev)),float(max(ev))])
result={'kramers_symmetry_broken_error':float(np.max(abs(K-T@K.conj()@T.conj().T))),
        'min_hermiticity_error':float(np.max(abs(K-K.conj().T))),
        'M1_M2_min_det':float(min(r[1] for r in S)),
        'M1_M2_max_imag':float(max(abs(r[2]) for r in S)),
        '2slice_certified_curvature_lower':float(1-beta*max(U)),
        'hessian_eigen_ranges':H,'all_det_tests':S}
assert result['kramers_symmetry_broken_error']>1e-3
assert result['min_hermiticity_error']<1e-12
assert result['M1_M2_min_det']>0
assert result['M1_M2_max_imag']<1e-8
assert all(v[0]>1-beta*max(U)-1e-4 and v[1]<1+1e-4 for v in H)
p=here.parent/'results'/'broken_symmetry_two_slice.json'
p.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='all_det_tests'},indent=2))
