#!/usr/bin/env python3
import hashlib,json,zipfile,os
from pathlib import Path
D=Path(__file__).parent
prev=Path('/mnt/data/DIRECT_HAMILTONIAN_THERMAL_V192_SLIM_CUMULATIVE_20261120.zip')
out=Path('/mnt/data/DIRECT_HAMILTONIAN_THERMAL_V193_SLIM_CUMULATIVE_20261120.zip')
exclude={'DIRECT_HAMILTONIAN_THERMAL_V192_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V192_INTEGRATED_20261120.pdf','V192_APPENDIX_EXTRACT_20261120.pdf','MANIFEST_V192.json'}
with zipfile.ZipFile(prev) as z: prior=[n for n in z.namelist() if n not in exclude and not n.endswith('/')];prevhash={n:hashlib.sha256(z.read(n)).hexdigest() for n in prior}
new=['V193_SINGLE_SITE_PROJECTED_LIOUVILLE_MEMORY_ADDITION.tex','DIRECT_HAMILTONIAN_THERMAL_V193_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V193_INTEGRATED_20261120.pdf','V193_APPENDIX_EXTRACT_20261120.pdf','PROOF_AUDIT_V193_KO.md','README_V193.md','BUILD_NOTES_V193.md','STATUS_V193.csv','V193_VERIFICATION.json','verify_v193.py','package_v193.py']
paths=sorted(set(prior+new))
for n in paths:
 f=D/n
 assert f.exists() and f.is_file(),n
 if n in prevhash: assert hashlib.sha256(f.read_bytes()).hexdigest()==prevhash[n],n
h={n:hashlib.sha256((D/n).read_bytes()).hexdigest() for n in paths}
manifest={'version':'V193','date_kst':'2026-11-20','file_count_excluding_manifest':len(paths),'sha256_by_path':h,'prior_preserved_files':len(prior), 'source_version':'V192 original slim extracted', 'bulk_Drude_zero_proved':False,'finite_positive_DC_proved':False,'nonlinear_Fourier_proved':False}
(D/'MANIFEST_V193.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED,compresslevel=7) as z:
 for n in paths+['MANIFEST_V193.json']:z.write(D/n,arcname=n)
with zipfile.ZipFile(out) as z:
 assert z.testzip() is None
 h2=json.loads(z.read('MANIFEST_V193.json'))
 assert len(z.namelist())==h2['file_count_excluding_manifest']+1
 for n,s in h2['sha256_by_path'].items():assert hashlib.sha256(z.read(n)).hexdigest()==s,n
print('V193_ZIP',out,'members',len(paths)+1,'prior_preserved',len(prior),'bytes',out.stat().st_size,'sha256',hashlib.sha256(out.read_bytes()).hexdigest())
