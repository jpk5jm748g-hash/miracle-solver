#!/usr/bin/env python3
"""Hard pre-experiment research gate; refuses to infer real materials from toy models.
This does NOT attempt ab-initio calculations without a specified crystal.
"""
import json, shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
materials=ROOT/'materials'
structures=[] if not materials.exists() else sorted(str(x.relative_to(ROOT)) for x in materials.rglob('*') if x.is_file() and x.suffix.lower() in {'.cif','.vasp','.poscar','.xyz'})
stages=[
 ('chemical_identity','Identified formula and verified structure, composition, atomic coordinates, disorder and provenance'),
 ('ambient_EOS','DFT free-energy versus volume and pressure; p=0.1 MPa at 300 K; decomposition and competing phases'),
 ('mechanical_stability','Elastic Hessian, relaxation and pressure quench path including uncertainty'),
 ('dynamical_stability','DFPT full-3D Brillouin-zone phonons, acoustic sum-rule, finite-T anharmonicity'),
 ('electronic_fermiology','Charge-neutral converged DFT electronic bands and Fermi surface'),
 ('electron_phonon','Same-structure full alpha2F(k,q,omega) and screened Coulomb/vertex with uncertainty'),
 ('conserving_superconductivity','Thermodynamic 300 K superconducting free energy and vertex-consistent gauge transverse kernel'),
 ('transport','Zero dissipative dc resistance under correctly ordered thermodynamic and dc limits, finite critical current'),
 ('manufacturing','Nonhypothetical stable synthesis/quench protocol, metrology and reproducibility controls')]
report={'model_four_tools': ['Gaussian','T3','solid torus','engineered Mobius orbital seam'],
        'target_K':300,'target_MPa':0.1,'candidate_structure_files':structures,
        'executables':{x:shutil.which(x) for x in ['pw.x','ph.x','epw.x','phonopy']},
        'all_required_material_gates_passed':False,'fabrication_release':'BLOCKED_NO_MATERIAL_CANDIDATE',
        'stages':[{'id':key,'required_evidence':desc,'status':'NOT_EVALUATED_NO_STRUCTURE','claim_prohibited':'material-level achievement without this evidence'} for key,desc in stages],
        'scope':'Research-model mathematics is not a certificate of a synthesized room-pressure 300 K superconductor. This machine-readable record is not a simulation result.'}
(ROOT/'results/EXPERIMENT_GATE_R27.json').write_text(json.dumps(report,indent=2))
print('R27_MATERIAL_GATE',report['fabrication_release'],len(structures),'material structure files')
