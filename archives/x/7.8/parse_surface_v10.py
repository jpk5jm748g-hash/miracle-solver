#!/usr/bin/env python3
"""Parse original QE surface benchmark archives; no solver called."""
import zipfile,re,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parent; out=[]
for p in sorted((ROOT/'github_solver').glob('qe_run_49106725867_public-sic110-slab-*.zip')):
 with zipfile.ZipFile(p) as z:
  assert z.testzip() is None
  s=z.read('relax.out').decode(); ini=z.read('relax.in').decode()
  names=z.namelist(); pseudo={k:hashlib.sha256(z.read(k)).hexdigest() for k in names if k.endswith('.UPF')}
  assert pseudo=={'pseudo/C.UPF':'f3538158e59976e2d05079f4b7bdf890ee0c40d3bc3f4c49198762049cc80037','pseudo/Si.UPF':'669fb75395a9d26973b0ea1ce8223bbcb30d3396c5d48bf5e794d1243c52375a'}
  success=('JOB DONE.' in s and 'End of BFGS Geometry Optimization' in s and 'bfgs converged' in s)
  row={'archive':p.name,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'pseudo_sha256':pseudo,'converged':success}
  if success:
   text=s.split('Begin final coordinates')[-1].split('End final coordinates')[0]
   coords=lambda q:[(v[0],*map(float,v[1:])) for v in re.findall(r'^\s*(Si|C)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s*$',q,re.M)]
   a=coords(ini.split('ATOMIC_POSITIONS angstrom')[1].split('K_POINTS')[0]); b=coords(text);assert len(a)==len(b) and [x[0] for x in a]==[x[0] for x in b]
   layer=lambda k:[j for j,r in enumerate(a) if abs(r[3]-k)<1e-6]; bottom=layer(min(r[3] for r in a));top=layer(max(r[3] for r in a));assert len(bottom)==len(top)==2
   rumple=lambda ids:abs(b[ids[0]][3]-b[ids[1]][3]);
   row.update(n_atoms=len(b),final_energy_Ry=float(re.findall(r'Final energy\s*=\s*([-\d.]+)',s)[-1]),gradient_error_Ry_Bohr=float(re.findall(r'Gradient error\s*=\s*([\d.Ee+\-]+)',s)[-1]),bfgs_steps=int(re.findall(r'bfgs converged in\s+\d+ scf cycles and\s+(\d+) bfgs steps',s)[-1]),bottom_rumpling_A=rumple(bottom),top_rumpling_A=rumple(top),initial_atoms=a,final_atoms=b)
  out.append(row)
(ROOT/'surface_v10_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps([{k:v for k,v in r.items() if k not in ['initial_atoms','final_atoms']} for r in out],indent=2))
