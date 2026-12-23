"""Public scalar-relativistic Cs electron-attachment benchmark.
No private data. EOM-EA-CCSD excitation energies, not a four-component weak amplitude."""
import sys,os,json
import numpy as np
import scipy,pyscf
from pyscf import gto,scf,cc,lib
lib.num_threads(2)
frozen=int(sys.argv[1]); spec=sys.argv[2]
R=4.8/52917.7210903
basis=gto.basis.load(spec,"Cs")
basis += [[l,[x,1.0]] for l in [0,1,2] for x in [0.002,0.006,0.018]]
mol=gto.M(atom="Cs 0 0 0",basis={"Cs":basis},unit="Bohr",charge=1,spin=0,nucmod="G",verbose=4,max_memory=4000)
mol.set_nuc_mod(0,3/(2*R*R))
mf=scf.RHF(mol).sfx2c1e();mf.conv_tol=1e-10;mf.max_cycle=100
E=mf.kernel();assert mf.converged
S=mf.get_ovlp();C=mf.mo_coeff
# Angular decomposition in nonorthogonal AO metric, which is block diagonal for one central atom.
loc=mol.ao_loc_nr()
weights=[]
for l in range(5):
    ids=np.concatenate([np.arange(loc[i],loc[i+1]) for i in range(mol.nbas) if mol.bas_angular(i)==l]) if any(mol.bas_angular(i)==l for i in range(mol.nbas)) else np.array([],dtype=int)
    X=C[ids,:];weights.append(np.einsum("ij,ik,kj->j",X,S[np.ix_(ids,ids)],X))
weights=np.array(weights)
# EOM initial guesses for the two lowest HF virtuals of each angular momentum.
vir=np.where(mf.mo_occ==0)[0]
for l in range(3): print("HF_VIRTUAL",l,[(int(i),float(mf.mo_energy[i])) for i in vir if weights[l,i]>.9][:10],flush=True)
mycc=cc.CCSD(mf,frozen=frozen);mycc.conv_tol=1e-9;mycc.conv_tol_normt=1e-7;mycc.max_cycle=80
ec,t1,t2=mycc.kernel();assert mycc.converged
eom=mycc.eomea_method();eom.conv_tol=1e-9;eom.max_cycle=100;eom.max_space=40
# Separate targeted guesses for s states, followed by a larger low-root solve.
mask=mycc.get_frozen_mask(); av=np.where(mask & (mf.mo_occ==0))[0]
nvir=len(av)
s_idx=np.where(weights[0,av]>.9)[0][:2]
p_idx=np.where(weights[1,av]>.9)[0][:6]
assert len(s_idx)==2 and len(p_idx)==6
guesses=[]
for k in np.r_[s_idx,p_idx]:
    r1=np.zeros(nvir);r1[k]=1
    guesses.append(eom.amplitudes_to_vector(r1,np.zeros((mycc.nocc,nvir,nvir))))
def collect(energies,vecs,conv,tag):
    result=[]
    for E,v,cv in zip(np.atleast_1d(energies),vecs,np.atleast_1d(conv)):
        r1,r2=eom.vector_to_amplitudes(v)
        norm=np.vdot(r1,r1).real
        wt=(weights[:,av]@abs(r1)**2)/max(norm,1e-300)
        imds=eom.make_imds()
        residual=np.linalg.norm(eom.matvec(v,imds)-E*v)
        result.append(dict(energy_Eh=float(np.real(E)),imag=float(np.imag(E)),converged=bool(cv),r1_norm_sq=float(norm),l_weights=wt.tolist(),residual=float(residual),dominant_virtual=int(av[np.argmax(abs(r1))])))
    print("ROOTS",tag,json.dumps(result),flush=True)
    return result
energies,vecs=eom.kernel(nroots=len(guesses),guess=guesses,koopmans=True)
target=collect(energies,vecs,eom.converged,"sp_targeted")
out=dict(pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__,python=sys.version,frozen=frozen,basis=spec,nao=mol.nao_nr(),nelectron=mol.nelectron,hf_Eh=float(E),ccsd_corr_Eh=float(ec),targeted=target)
open("cs-ea-sp.json","w").write(json.dumps(out,indent=2))
print("RESULT",json.dumps(out),flush=True)
assert all(z["converged"] and abs(z["imag"])<1e-8 for z in target)
