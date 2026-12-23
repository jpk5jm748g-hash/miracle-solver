import json, platform, traceback
import numpy as np
import pyscf
from pyscf import gto, dft, tdscf, lib
lib.num_threads(2)
print("PySCF",pyscf.__version__,platform.platform(),flush=True)
results=[]
for basis in ("def2-svp","def2-tzvp"):
    # Public experimental X-state distances from Molecules 30, 1950 (2025), Table 1.
    mol=gto.M(atom="Ca 0 0 0; O 0 0 1.9746; H 0 0 2.9308",unit="Angstrom",basis=basis,charge=0,spin=1,verbose=4,max_memory=1800)
    mf=dft.UKS(mol); mf.xc="pbe0"; mf.grids.level=3
    mf.conv_tol=1e-9; mf.max_cycle=100
    e=mf.kernel()
    row=dict(basis=basis,geometry_angstrom=mol.atom_coords(unit="Angstrom").tolist(),converged=bool(mf.converged),energy_Eh=float(e),spin_square=float(mf.spin_square()[0]),nao=mol.nao_nr(),nelectron=mol.nelectron,orbital_energies_Eh=np.asarray(mf.mo_energy).tolist(),orbital_occupations=np.asarray(mf.mo_occ).tolist(),dipole_D=np.asarray(mf.dip_moment(unit="Debye")).tolist())
    if not mf.converged: raise RuntimeError("SCF did not converge")
    try:
        td=tdscf.TDA(mf); td.nstates=6; td.conv_tol=1e-7; td.max_cycle=100
        td.kernel()
        row["tda_converged"]=np.asarray(td.converged).tolist()
        row["tda_energies_eV"]=(np.asarray(td.e)*27.211386245988).tolist()
        row["tda_oscillator_strengths"]=np.asarray(td.oscillator_strength()).tolist()
    except Exception as err:
        row["tda_error"]=repr(err); traceback.print_exc()
    results.append(row)
    print("BENCHMARK_JSON "+json.dumps(row,sort_keys=True),flush=True)
    with open("caoh_results.json","w") as f: json.dump(results,f,indent=2)
