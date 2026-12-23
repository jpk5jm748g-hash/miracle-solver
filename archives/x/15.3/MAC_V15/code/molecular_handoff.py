"""Actual molecular graphs, neutral fixed-topology force-field MD and model pi spectra.
No charged-state ab initio calculation or reactive MD is claimed. DFT decks are prospective.
"""
from pathlib import Path
import json, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors, rdEHTTools
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'quantum_inputs'; OUT.mkdir(exist_ok=True)
SMILES={'pyrene':'c1cc2ccc3cccc4ccc(c1)c2c34','dma':'CN(C)c1ccccc1'}
# units: Angstrom, fs, kcal/mol, dalton; acceleration conversion kcal/mol/A / dalton -> A/fs^2.
ACC=4.184e-4; KT=.00198720425864083*298.15

def calc(m,dt,seed):
 props=AllChem.MMFFGetMoleculeProperties(m); conf=m.GetConformer(); q=np.array(m.GetConformer().GetPositions()); masses=np.array([a.GetMass() for a in m.GetAtoms()])[:,None]; rng=np.random.default_rng(seed); v=rng.normal(size=q.shape)*np.sqrt(ACC*KT/masses); gamma=.01;c=np.exp(-gamma*dt); sigma=np.sqrt((1-c*c)*ACC*KT/masses)
 def field(x):
  for i,p in enumerate(x):conf.SetAtomPosition(i,p.tolist())
  return AllChem.MMFFGetMoleculeForceField(m,props)
 def f(x):return -ACC*np.array(field(x).CalcGrad()).reshape(x.shape)/masses
 def e(x):return field(x).CalcEnergy()
 a=f(q); energies=[]; temps=[]; rg=[]
 for i in range(round(1000/dt)):
  v+=.5*dt*a;q+=.5*dt*v;v=c*v+sigma*rng.normal(size=q.shape);q+=.5*dt*v;a=f(q);v+=.5*dt*a
  if i%max(1,round(5/dt))==0:
   energies.append(e(q));temps.append(float(np.sum(masses*v*v)/(ACC*3*len(masses)*.00198720425864083))); center=np.sum(masses*q,axis=0)/masses.sum(); rg.append(float(np.sqrt(np.sum(masses*(q-center)**2)/masses.sum())))
 assert np.all(np.isfinite(q)) and np.all(np.isfinite(energies))
 return dict(dt_fs=dt,duration_fs=1000,samples=len(energies),mean_potential_kcal_mol=float(np.mean(energies)),mean_kinetic_temperature_K=float(np.mean(temps)),mean_radius_gyration_A=float(np.mean(rg)))

def deck(name,m,charge,mult,basis):
 coords='\n'.join(f'{a.GetSymbol()} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}' for a,p in zip(m.GetAtoms(),m.GetConformer().GetPositions()))
 return f'''start {name}\ngeometry units angstrom noautoz\n{coords}\nend\ncharge {charge}\nbasis\n * library {basis}\nend\ndft\n xc pbe0\n mult {mult}\n {'odft' if mult!=1 else ''}\n convergence energy 1e-8 density 1e-7\n iterations 200\nend\ntask dft energy\n'''

def main():
 result={}
 for name,s in SMILES.items():
  mol=Chem.MolFromSmiles(s); key=Chem.MolToInchiKey(mol); formula=rdMolDescriptors.CalcMolFormula(mol); m=Chem.AddHs(mol); params=AllChem.ETKDGv3();params.randomSeed=20261126;assert AllChem.EmbedMolecule(m,params)==0; rc=AllChem.MMFFOptimizeMolecule(m,maxIters=1000); assert rc==0
  Chem.MolToXYZFile(m,str(OUT/f'{name}_neutral.xyz'))
  for basis,suffix in [('def2-svp','svp'),('aug-cc-pvdz','aug')]:
   for q,mult,tag in [(0,1,'neutral'),(-1 if name=='pyrene' else 1,2,'ion')]:
    job=f'{name}_{tag}_{suffix}';(OUT/f'{job}.nw').write_text(deck(job,m,q,mult,basis))
  # Model Hückel Hamiltonian H/|beta|, C site 0, N site -0.5, hopping -1.
  idx=[a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic() or a.GetAtomicNum()==7]; H=np.zeros((len(idx),len(idx))); pos={v:i for i,v in enumerate(idx)}
  for i in idx:
   if mol.GetAtomWithIdx(i).GetAtomicNum()==7:H[pos[i],pos[i]]=-.5
  for b in mol.GetBonds():
   i,j=b.GetBeginAtomIdx(),b.GetEndAtomIdx()
   if i in pos and j in pos:H[pos[i],pos[j]]=H[pos[j],pos[i]]=-1
  eig,V=np.linalg.eigh(H); n=16 if name=='pyrene' else 8; orb=n//2 if name=='pyrene' else n//2-1
  ok,eh=rdEHTTools.RunMol(m,keepOverlapAndHamiltonianMatrices=True);assert ok
  eps=eh.GetOrbitalEnergies(); ne=eh.numElectrons; assert ne%2==0
  eht=dict(valence_electrons=ne,orbitals=eh.numOrbitals,HOMO_eV=float(eps[ne//2-1]),LUMO_eV=float(eps[ne//2]),gap_eV=float(eps[ne//2]-eps[ne//2-1]),orbital_energies_eV=eps.tolist(),atomic_charges=eh.GetAtomicCharges().tolist())
  result[name]=dict(eht=eht,formula=formula,inchikey=key,atoms=m.GetNumAtoms(),MMFF_geometry_converged=True,model_pi_orbitals=len(idx),model_eigenvalues=eig.tolist(),model_frontier_energy_beta_units=float(eig[orb]),model_frontier_site_probabilities=(V[:,orb]**2).tolist(),md=[calc(Chem.Mol(m),dt,20261126) for dt in [.5,.25]])
 (ROOT/'results/molecular_handoff.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
if __name__=='__main__':main()
