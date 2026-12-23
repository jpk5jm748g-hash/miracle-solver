"""Molecule-specific graph/atom balance, neutral fixed-connectivity MD, and prospective DFT decks.
No reactive barrier, hyperfine tensor, or solution phase calculation is claimed.
"""
from pathlib import Path
from collections import Counter
import json, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from molecular_handoff import calc,deck
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'quantum_inputs'/'pivalaldehyde';OUT.mkdir(exist_ok=True)
SMILES={'ketone':'CC(C)(C)C(=O)C(C)(C)C','pivalaldehyde':'CC(C)(C)C=O','isobutene':'C=C(C)C','pivaloyl':'CC(C)(C)[C]=O','tertbutyl':'C[C](C)C','carbon_monoxide':'[C-]#[O+]','tetramethylbutane':'CC(C)(C)C(C)(C)C','isobutane':'CC(C)C','n_decane':'CCCCCCCCCC'}
REACTIONS={'cleavage':{'ketone':-1,'pivaloyl':1,'tertbutyl':1},'target':{'pivaloyl':-1,'tertbutyl':-1,'pivalaldehyde':1,'isobutene':1},'return':{'pivaloyl':-1,'tertbutyl':-1,'ketone':1},'decarbonylation':{'pivaloyl':-1,'tertbutyl':1,'carbon_monoxide':1},'combination':{'tertbutyl':-2,'tetramethylbutane':1},'disproportionation':{'tertbutyl':-2,'isobutane':1,'isobutene':1}}

def main():
    atoms={}; result={}
    for name,s in SMILES.items():
        m=Chem.AddHs(Chem.MolFromSmiles(s)); atoms[name]=Counter(a.GetSymbol() for a in m.GetAtoms()); radicals=sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()); mult=radicals+1; ne=sum(a.GetAtomicNum() for a in m.GetAtoms()); assert (ne+mult)%2==1
        params=AllChem.ETKDGv3();params.randomSeed=20261127
        assert AllChem.EmbedMolecule(m,params)==0,name
        ff='none'
        if AllChem.MMFFHasAllMoleculeParams(m):
            rc=AllChem.MMFFOptimizeMolecule(m,maxIters=2000);ff='MMFF' if rc==0 else 'MMFF_NOT_CONVERGED'
        elif AllChem.UFFHasAllMoleculeParams(m):
            rc=AllChem.UFFOptimizeMolecule(m,maxIters=2000);ff='UFF' if rc==0 else 'UFF_NOT_CONVERGED'
        Chem.MolToXYZFile(m,str(OUT/f'{name}.xyz'))
        for basis,suffix in [('def2-svp','svp'),('aug-cc-pvdz','aug')]:
            job=f'{name}_{suffix}';(OUT/f'{job}.nw').write_text(deck(job,m,0,mult,basis))
        # Ketone triplet deck is a single-point state calculation at the same geometry, not photodynamics.
        if name=='ketone':
            (OUT/'ketone_triplet_svp.nw').write_text(deck('ketone_triplet_svp',m,0,3,'def2-svp'))
        row=dict(formula=rdMolDescriptors.CalcMolFormula(m),atoms=m.GetNumAtoms(),electrons=ne,multiplicity=mult,geometry=ff,DFT_status='UNEXECUTED_INPUT')
        if name in ['ketone','pivalaldehyde','isobutene','n_decane']:
            assert ff=='MMFF';row['md']=[calc(Chem.Mol(m),dt,20261127) for dt in [.5,.25]]
        result[name]=row
    checks={}
    for key,reaction in REACTIONS.items():
        bal={el:sum(sto*atoms[name][el] for name,sto in reaction.items()) for el in ['C','H','O']}; assert not any(bal.values());checks[key]=bal
    data=dict(scope='isolated molecule fixed-connectivity trajectories at 298.15 K; not the n-decane solution reaction or reactive MD',molecules=result,atom_balance=checks,actual_DFT='NOT_RUN_NO_ENGINE')
    (ROOT/'results/real_target_v5.json').write_text(json.dumps(data,indent=2));print(json.dumps(data,indent=2))
if __name__=='__main__':main()
