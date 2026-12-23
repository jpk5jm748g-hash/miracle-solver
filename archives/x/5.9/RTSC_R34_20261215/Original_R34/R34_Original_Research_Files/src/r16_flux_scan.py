#!/usr/bin/env python3
"""Actual 300 K finite-volume free energy flux scan; half-flux periodicity
is a designed single-electron holonomy, not a superconductivity signature."""
import sys,json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'src'))
from r16_flux_finite_density import thermodynamic_free_energy
rows=[]
for pairs in [1,2]:
 for phi in [0.,.0625,.125,.1875,.25]:
  tic=time.perf_counter()
  F=thermodynamic_free_energy(pairs,3,.055,phi)
  rows.append(dict(pairs=pairs,phi=phi,F_eV=F,nph=3))
  print('n_pairs',pairs,'flux',phi,'free_energy_eV',F,'wall_s',round(time.perf_counter()-tic,2),flush=True)
(ROOT/'results/r16_flux_scan.json').write_text(json.dumps(rows,indent=2))
