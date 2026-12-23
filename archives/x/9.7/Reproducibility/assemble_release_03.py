#!/usr/bin/env python3
"""Create R51 slim cumulative release: one master manuscript, all valid sources, no archives."""
from pathlib import Path
import zipfile,hashlib,re
P=Path(__file__).resolve().parent
OUT=Path('/mnt/data/UNCERTAINTY_GAUSSIAN_T3_SOLIDTORUS_MOBIUS_PI_R51_SLIM_CUMULATIVE_20261013.zip')
files=[]
for f in P.iterdir():
 if not f.is_file():continue
 n=f.name
 if n.startswith('UNCERTAINTY_R') and n not in ('UNCERTAINTY_R51_CUMULATIVE.pdf','UNCERTAINTY_R51_CUMULATIVE.tex'):continue
 if n.endswith(('.py','.json')) or re.fullmatch('R\d+_section\.tex',n) or n.startswith('R') and n.endswith(('.pdf','.png')):
  files.append(f)
 elif n in ('UNCERTAINTY_R51_CUMULATIVE.pdf','UNCERTAINTY_R51_CUMULATIVE.tex','README_KO_R51.md','AUDIT_MASTER_KO_R51.md'):
  files.append(f)
files=sorted(set(files),key=lambda f:f.name)
assert len(files)>100,len(files)
assert sum(1 for f in files if f.name.startswith('UNCERTAINTY_') and f.suffix=='.pdf')==1
assert all((P/(f'R{i}_section.tex')) in files for i in range(38,52))
manifest=''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.name+'\n' for f in files)
(P/'SHA256SUMS_R51.txt').write_text(manifest)
with zipfile.ZipFile(OUT,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
 for f in files:z.write(f,f.name)
 z.write(P/'SHA256SUMS_R51.txt','SHA256SUMS_R51.txt')
with zipfile.ZipFile(OUT) as z:
 bad=z.testzip()
 assert bad is None,bad
 assert 'UNCERTAINTY_R51_CUMULATIVE.tex' in z.namelist()
 assert 'exact_ac_pulse.json' in z.namelist()
 assert len(z.namelist())==len(files)+1
 print('zip',str(OUT),'size',OUT.stat().st_size,'entries',len(z.namelist()),'sha256',hashlib.sha256(OUT.read_bytes()).hexdigest())
