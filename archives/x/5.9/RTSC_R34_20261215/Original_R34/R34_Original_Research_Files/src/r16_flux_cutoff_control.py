#!/usr/bin/env python3
"""Reproduce oscillator-cutoff controls for two-pair 300 K ring curvatures."""
import json, math
from pathlib import Path
from r16_flux_finite_density import thermodynamic_free_energy
ROOT=Path(__file__).resolve().parent.parent
rows=[]
for nph in [2,3,4]:
 for center in [0.,.25]:
  step=.01
  fs=[thermodynamic_free_energy(2,nph,.055,phi) for phi in (center-step,center,center+step)]
  curvature=(fs[0]+fs[2]-2*fs[1])/step**2/(2*math.pi)**2
  rows.append(dict(n_pairs=2,nph=nph,phi_center=center,step=step,D_twist_eV_per_cell=curvature,free_energy_center_eV=fs[1]))
  print(nph,center,curvature,flush=True)
(ROOT/'results/r16_flux_cutoff_control.json').write_text(json.dumps(rows,indent=2))
