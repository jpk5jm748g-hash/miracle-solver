#!/usr/bin/env python3
"""Create V194 slim cumulative ZIP, preserving all predecessor research modules and exact dependencies."""
from pathlib import Path
import json,hashlib,zipfile,os
ROOT=Path(__file__).resolve().parent
OUT=Path('/mnt/data/DIRECT_HAMILTONIAN_THERMAL_V194_SLIM_CUMULATIVE_20261122.zip')
PREV=Path('/mnt/data/DIRECT_HAMILTONIAN_THERMAL_V193_SLIM_CUMULATIVE_20261120.zip')
EXCLUDE={
 'DIRECT_HAMILTONIAN_THERMAL_V193_CUMULATIVE_SOURCE.tex',
 'DIRECT_HAMILTONIAN_THERMAL_V193_INTEGRATED_20261120.pdf',
 'V193_APPENDIX_EXTRACT_20261120.pdf',
 'MANIFEST_V193.json',
 'DIRECT_HAMILTONIAN_THERMAL_V194_CUMULATIVE_SOURCE.pdf',
}
ASSETS=[]
for p in ROOT.rglob('*'):
    if not p.is_file():continue
    rel=p.relative_to(ROOT).as_posix()
    if rel in EXCLUDE or rel=='MANIFEST_V194.json':continue
    if rel.startswith('v194_page_') or rel.startswith('preview_'):continue
    if rel.endswith(('.aux','.log','.toc','.out','.synctex.gz','.png','.zip','.pyc')):continue
    if '/__pycache__/' in rel:continue
    ASSETS.append((rel,p))
ASSETS=sorted(ASSETS)
assert len(ASSETS)>300,len(ASSETS)
paths={x[0] for x in ASSETS}
for necessary in ('DIRECT_HAMILTONIAN_THERMAL_V194_INTEGRATED_20261122.pdf',
 'DIRECT_HAMILTONIAN_THERMAL_V194_CUMULATIVE_SOURCE.tex',
 'V194_FINITE_TIME_MORI_DEFECT_AND_RESOLVENT_ENDPOINTS_ADDITION.tex',
 'V194_APPENDIX_EXTRACT_20261122.pdf','verify_v194.py','V191_IMMUTABLE_APPENDIX_20261119.pdf'):
    assert necessary in paths, necessary
for i in range(120,194):
    if i==191: continue
    # source module versions need not be called uniformly before V177
    if i>=177:
        assert any(p.startswith(f'V{i}_') and p.endswith('.tex') for p in paths),f'prior research theorem source missing V{i}'
with zipfile.ZipFile(PREV,'r') as z:
    historic=[i for i in z.infolist() if not i.is_dir() and i.filename not in EXCLUDE]
    for entry in historic:
        assert entry.filename in paths, 'missing predecessor: '+entry.filename
        assert z.read(entry.filename)==(ROOT/entry.filename).read_bytes(), 'modified predecessor: '+entry.filename
prior=len(historic)

sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
manifest={'version':'V194','date_kst':'2026-11-22','files':[{'path':rel,'sha256':sha(p),'size':p.stat().st_size} for rel,p in ASSETS],
          'preserved_v193_files':prior,'excluded_superseded_previous':sorted(EXCLUDE & {i.filename for i in zipfile.ZipFile(PREV).infolist()}),
          'new_pdf_pages':541,'proven_results':['true projected Hamiltonian flow/mean-force quadratic mismatch',
          'energy-cutoff exact finite-time Duhamel source identity','positive high-regulator resolvent defect',
          'two invariant projections zero-regulator identity'],
          'unproved_endpoints':['bulk D_g=0','positive finite Green-Kubo DC','inhomogeneous N^2 nonlinear Fourier hydrodynamics']}
manifest_path=ROOT/'MANIFEST_V194.json'
manifest_path.write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
ASSETS.append(('MANIFEST_V194.json',manifest_path))
with zipfile.ZipFile(OUT,'w',zipfile.ZIP_DEFLATED,compresslevel=9,allowZip64=True) as z:
    for rel,p in sorted(ASSETS):z.write(p,arcname=rel)
with zipfile.ZipFile(OUT,'r') as z:
    assert z.testzip() is None
    for item in manifest['files']:
        assert hashlib.sha256(z.read(item['path'])).hexdigest()==item['sha256']
    assert set(z.namelist())=={rel for rel,p in ASSETS}
print(json.dumps({'zip':str(OUT),'zip_sha256':sha(OUT),'file_count':len(ASSETS),
                  'preserved_v193':prior,'manifest_sha256':sha(manifest_path)},indent=2))
