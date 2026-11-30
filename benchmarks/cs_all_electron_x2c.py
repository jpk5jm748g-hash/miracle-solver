# Standard public neutral/ion all-electron scalar-X2C energy benchmark.
# No private manuscript data. Not an APV matrix element or four-component RCC.
import json,sys,os
import numpy as np
from pyscf import gto,scf,mp,lib
import pyscf
lib.num_threads(2)
out={"pyscf":pyscf.__version__,"python":sys.version,"numpy":np.__version__,"model":"point nucleus, spin-free X2C one-electron, contracted ANO-RCC, unrestricted HF and frozen-core UMP2"}
for spec in ["ano-rcc@7s6p4d1f","ano-rcc@8s7p5d2f"]:
    rows={}
    for charge,spin in [(0,1),(1,0)]:
        mol=gto.M(atom="Cs 0 0 0",basis=spec,charge=charge,spin=spin,unit="Bohr",verbose=0,max_memory=3500)
        hf=scf.UHF(mol).sfx2c1e()
        hf.conv_tol=1e-10
        hf.max_cycle=100
        ehf=hf.kernel()
        if not hf.converged: raise RuntimeError("HF not converged")
        # Retain 5s,5p,6s (or 5s,5p in ion); freeze first 23 doubly occupied orbitals.
        corr=mp.UMP2(hf,frozen=23)
        emp2,_=corr.kernel()
        rows[str(charge)]={"electrons":mol.nelectron,"nao":mol.nao_nr(),"HF_Eh":float(ehf),"MP2_correlation_Eh":float(emp2),"S2":float(hf.spin_square()[0]),"converged":bool(hf.converged)}
    rows["IE_HF_eV"]=(rows["1"]["HF_Eh"]-rows["0"]["HF_Eh"])*27.211386245988
    rows["IE_MP2_eV"]=(rows["1"]["HF_Eh"]+rows["1"]["MP2_correlation_Eh"]-rows["0"]["HF_Eh"]-rows["0"]["MP2_correlation_Eh"])*27.211386245988
    out[spec]=rows
    print(json.dumps({spec:rows}),flush=True)
print(json.dumps(out,indent=2))
open("cs-x2c.json","w").write(json.dumps(out,indent=2))
