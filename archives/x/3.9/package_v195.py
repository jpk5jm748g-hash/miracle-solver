#!/usr/bin/env python3
"""Create the authoritative V195 slim cumulative archive, auditing V194 preservation."""
from pathlib import Path
import zipfile,hashlib,json
ROOT=Path(__file__).resolve().parent
PREV=Path('/mnt/data/DIRECT_HAMILTONIAN_THERMAL_V194_SLIM_CUMULATIVE_20261122.zip')
OUT=Path('/mnt/data/DIRECT_HAMILTONIAN_THERMAL_V195_SLIM_CUMULATIVE_20261123.zip')
EXCLUDE={
 'DIRECT_HAMILTONIAN_THERMAL_V194_INTEGRATED_20261122.pdf',
 'DIRECT_HAMILTONIAN_THERMAL_V194_CUMULATIVE_SOURCE.tex',
 'V194_APPENDIX_EXTRACT_20261122.pdf',
 'MANIFEST_V194.json',
 'DIRECT_HAMILTONIAN_THERMAL_V194_CUMULATIVE_SOURCE.pdf',
}
META={'MANIFEST_V195.json','SHA256SUMS_V195.txt'}
ASSETS=[]
for p in ROOT.rglob('*'):
    if not p.is_file():continue
    rel=p.relative_to(ROOT).as_posix()
    if rel in EXCLUDE or rel in META:continue
    if rel.startswith('v195-page-') or rel.startswith('preview_'):continue
    if rel.endswith(('.aux','.log','.toc','.out','.synctex.gz','.png','.zip','.pyc')):continue
    if '/__pycache__/' in rel:continue
    ASSETS.append((rel,p))
ASSETS=sorted(ASSETS)
paths={rel for rel,p in ASSETS}
for necessary in (
 'DIRECT_HAMILTONIAN_THERMAL_V195_INTEGRATED_20261123.pdf',
 'DIRECT_HAMILTONIAN_THERMAL_V195_CUMULATIVE_SOURCE.tex',
 'V195_PASSIVE_EXACT_MORI_MEMORY_AND_FORCE_CURVATURE_ADDITION.tex',
 'V195_APPENDIX_EXTRACT_20261123.pdf','verify_v195.py',
 'V195_VERIFICATION.json','PROOF_AUDIT_V195_KO.md','STATUS_V195.csv',
 'V191_IMMUTABLE_APPENDIX_20261119.pdf',
 'V194_FINITE_TIME_MORI_DEFECT_AND_RESOLVENT_ENDPOINTS_ADDITION.tex',
 ):
    assert necessary in paths,necessary
with zipfile.ZipFile(PREV,'r') as old:
    old_members={x.filename:old.read(x.filename) for x in old.infolist() if not x.is_dir()}
    unchanged=0
    for name,data in old_members.items():
        if name in EXCLUDE:continue
        assert name in paths, f'predecessor member missing {name}'
        assert (ROOT/name).read_bytes()==data, f'predecessor member byte-diff {name}'
        unchanged+=1

sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
manifest={
 'version':'V195','date_kst':'2026-11-23',
 'file_count_before_metadata':len(ASSETS),
 'old_unchanged_members':unchanged,
 'old_superseded_members':sorted(set(old_members)&EXCLUDE),
 'authoritative_pages':544,'new_pages':3,
 'proven':['volume-uniform conditional genuine force variance',
 'positive original-versus-effective momentum autocorrelation curvature',
 'explicit uniform third local Liouville moment',
 'bounded original-generator exact Mori-Schur and positive-real memory',
 'strong original-resolvent recovery and ordered infrared readout'],
 'unproved':['bulk positive-g Drude mass zero','finite strictly positive DC Green-Kubo conductivity',
 'inhomogeneous nonlinear N² Fourier hydrodynamics'],
 'files':[{'path':rel,'size':p.stat().st_size,'sha256':sha(p)} for rel,p in ASSETS]
}
mp=ROOT/'MANIFEST_V195.json'
mp.write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
ASSETS.append((mp.name,mp))
checks=ROOT/'SHA256SUMS_V195.txt'
checks.write_text(''.join(f'{sha(p)}  {rel}\n' for rel,p in sorted(ASSETS)))
ASSETS.append((checks.name,checks))
with zipfile.ZipFile(OUT,'w',zipfile.ZIP_DEFLATED,compresslevel=9,allowZip64=True) as z:
    for rel,p in sorted(ASSETS):z.write(p,arcname=rel)
with zipfile.ZipFile(OUT,'r') as z:
    assert z.testzip() is None
    for item in manifest['files']:
        assert hashlib.sha256(z.read(item['path'])).hexdigest()==item['sha256'],item['path']
    assert {i.filename for i in z.infolist()}=={rel for rel,p in ASSETS}
print(json.dumps({'zip':str(OUT),'sha256':sha(OUT),'file_count':len(ASSETS),
                  'old_members_preserved':unchanged,'old_members_superseded':sorted(set(old_members)&EXCLUDE),
                  'manifest_sha256':sha(mp)},indent=2))
