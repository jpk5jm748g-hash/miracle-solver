"""SU(2) gauge covariance and Z2 Wilson holonomy genuinely affect Z."""
from pathlib import Path
import importlib.util, numpy as np, itertools, json
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('soc',here/'kramers_soc_verify.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
beta=.61;M=2;U=np.array([.55,.68,.44,.61]);tau=beta/M

def ising_integral(K):
    lam=np.arccosh(np.exp(tau*U/2))
    E=mod.expm(-tau*K)
    Z=0.
    for c in itertools.product((-1,1),repeat=4*M):
        phi=np.array(c).reshape(M,4);B=np.eye(8,dtype=complex)
        for j in range(M):
            D=np.repeat(np.exp(lam*phi[j]),2)
            B=E@(D[:,None]*B)
        Z+=np.exp(-np.sum(lam[None,:]*phi))*np.linalg.det(np.eye(8)+B)
    return Z.real*2**(-4*M)*np.exp(-beta*sum(U)/4)
Kminus=mod.make_kinetic((2,2),twist=(-1,1,1))
Kplus=mod.make_kinetic((2,2),twist=(1,1,1))
zminus=ising_integral(Kminus);zplus=ising_integral(Kplus)
rng=np.random.default_rng(8123)
angles=rng.uniform(-1,1,size=4)
G=np.zeros((8,8),dtype=complex)
for x,phi in enumerate(angles):
    G[2*x:2*x+2,2*x:2*x+2]=mod.link(phi,mod.SY)
Kg=G@Kminus@G.conj().T
phi=rng.normal(size=(M,4))
d0,w0=mod.det_weight(Kminus,U,beta,M,phi)
d1,w1=mod.det_weight(Kg,U,beta,M,phi)
out={'M':M,'Z_minus_twist':float(zminus),'Z_plus_twist':float(zplus),
     'absolute_partition_change':float(abs(zminus-zplus)),
     'SU2_gauge_configuration_relerr':float(abs(w0-w1)/abs(w0)),
     'SU2_gauge_equiv_matrix_norm':float(np.linalg.norm(Kminus-G.conj().T@Kg@G))}
assert out['absolute_partition_change']>1e-2
assert out['SU2_gauge_configuration_relerr']<1e-12
outp=here.parent/'results'/'soc_gauge_holonomy.json';outp.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
