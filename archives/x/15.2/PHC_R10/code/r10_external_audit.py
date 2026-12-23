#!/usr/bin/env python3
"""Verify recovered byte-identical GitHub artifacts and audit solver results.
The audits are numerical diagnostics, not rigorous continuum certificates.
"""
from pathlib import Path
import hashlib,json,zipfile
ROOT=Path(__file__).resolve().parents[1]; raw=ROOT/'R10/raw'; out=ROOT/'R10/diagnostics'
refs={
 'PHC_R9_analytic_disk_original.zip':(49076325942,16660049980,'699f23e9978b19ddbf0b2b5ed77f965a5e1e55d36cafdaebfdff5dcda3ca06d0'),
 'analytic-disk-bounded-reference.zip':(49242535682,16729388074,'21558e1ad2da429ad48736086a6a562a51a10abe33f950284b09b32cacfe2f59'),
 'diffusion-fem-reference.zip':(49242535751,16728874898,'d976e60234eb6cc4559f32be6418c67588632c9334b4c9deeec59b120d2ea632'),
 'public-reference-original-logs.zip':(49243318000,16730830791,'ada45bff8390cbdf137b1ccbd5b84c30804dfce6fa43cbe977fba74f70db0b24'),
 'public-reference-original-logs-recovered.zip':(49243552509,16730956167,'ffe3f630127b3b65b99c276ba64e73e88930401b43331dc7b162c670ab83bd03')}
metadata={}
for name,(run,art,sha) in refs.items():
    p=raw/name;assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        metadata[name]=dict(run_id=run,artifact_id=art,sha256=sha,size=p.stat().st_size,files=z.namelist())
with zipfile.ZipFile(raw/'analytic-disk-bounded-reference.zip') as z:
    b=json.loads(z.read('analytic_results.json')); (out/'analytic_disk_B.py').write_bytes(z.read('analytic_disk.py'))
    (out/'analytic_disk_B_original.json').write_bytes(z.read('analytic_results.json'))
with zipfile.ZipFile(raw/'diffusion-fem-reference.zip') as z:
    fem=json.loads(z.read('fem_results.json')); (out/'diffusion_reference.py').write_bytes(z.read('diffusion_reference.py'))
    (out/'fem_results_original.json').write_bytes(z.read('fem_results.json'))
with zipfile.ZipFile(raw/'PHC_R9_analytic_disk_original.zip') as z:
    (out/'r9_analytic_disk_original.py').write_bytes(z.read('analytic_disk.py'))
    (out/'r9_analytic_results_original.json').write_bytes(z.read('analytic_results.json'))
assert len(b)==3 and [r['nG'] for r in b]==[113,221,357]
assert all(r['analytic'] and min(r['R'],r['T'],r['Aau'],r['Afto'])>=0 and abs(1-sum(r[k] for k in ['R','T','Aau','Afto']))<1e-12 for r in b)
assert b[0]['volume_flux_difference']<1e-11
assert len(fem)==3 and all(fem[i]['l2']>fem[i+1]['l2'] for i in range(2))
assert max(r['balance'] for r in fem)<1e-10
with zipfile.ZipFile(raw/'public-reference-original-logs.zip') as z:
    inv=z.read('inventory.txt').decode();err=z.read('job-151492300121.stderr').decode()
    assert inv.count('UNAVAILABLE')==15
    (out/'first_log_archive_inventory.txt').write_text(inv)
    (out/'first_log_archive_error.txt').write_text(err)
with zipfile.ZipFile(raw/'public-reference-original-logs-recovered.zip') as z:
    inv=z.read('inventory.txt').decode(); assert inv.count('RECOVERED')==15 and 'UNAVAILABLE' not in inv
    total=0
    for line in z.read('SHA256SUMS.txt').decode().splitlines():
        sha,name=line.split(maxsplit=1); name=name.strip().lstrip('*'); assert hashlib.sha256(z.read(name)).hexdigest()==sha
    for name in z.namelist():
        if name.endswith('.log'): assert z.getinfo(name).file_size>0; total+=z.getinfo(name).file_size
    (out/'recovered_log_inventory.txt').write_text(inv)
res=dict(recovered_original_logs=15,recovered_log_bytes=total,artifacts=metadata,RCWA_B=b,RCWA_last_relative_A_change=abs(b[-1]['Aau']-b[-2]['Aau'])/b[-1]['Aau'],RCWA_max_closure=max(r['closure'] for r in b),FEM=fem,FEM_max_flux_balance=max(r['balance'] for r in fem),first_log_archive_failures=15,scope='Both specialized solver runs completed. FEM uses manufactured unit cube, no physical reactor CFD. RCWA coefficients are analytic but finite Fourier basis and floating-point evaluated. No continuum numerical certificate.')
(ROOT/'verification/r10_external_audit.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2));print('PASS: original archive digests and numerical diagnostics')
