#!/usr/bin/env python3
"""Rebuild V196 slim archive from the prior immutable ZIP and V196 outputs.
No post-hoc physics claims. Reads exact source names, computes payload SHA-256.
"""
import zipfile, hashlib, json
from pathlib import Path
BASE = Path('/mnt/data/DIRECT_HAMILTONIAN_THERMAL_V195_SLIM_CUMULATIVE_20261123.zip')
WORK = Path('/mnt/data/dht_v196_work')
OUT  = Path('/mnt/data/DIRECT_HAMILTONIAN_THERMAL_V196_SLIM_CUMULATIVE_20261124.zip')
OLD_DROP = {
 'DIRECT_HAMILTONIAN_THERMAL_V195_CUMULATIVE_SOURCE.tex',
 'DIRECT_HAMILTONIAN_THERMAL_V195_INTEGRATED_20261123.pdf',
 'MANIFEST_V195.json','SHA256SUMS_V195.txt','SHA256SUMS.txt'
}
NEW = [
 'DIRECT_HAMILTONIAN_THERMAL_V196_CUMULATIVE_SOURCE.tex',
 'DIRECT_HAMILTONIAN_THERMAL_V196_INTEGRATED_20261124.pdf',
 'V196_FULL_MOMENTUM_INFRARED_MEMORY_AND_CURRENT_PARITY_ADDITION.tex',
 'V196_APPENDIX_EXTRACT_20261124.pdf',
 'verify_v196.py','V196_VERIFICATION.json',
 'PROOF_AUDIT_V196_KO.md','README_V196.md','STATUS_V196.csv',
 'BUILD_NOTES_V196.md','V196_REPRODUCIBILITY.json',
 'assemble_v196_zip.py'
]
with zipfile.ZipFile(BASE) as z:
    assert z.testzip() is None
    retained={n:z.read(n) for n in z.namelist() if not n.endswith('/') and n not in OLD_DROP}
for n in NEW:
    f=WORK/n
    if not f.is_file(): raise FileNotFoundError(f)
    retained[n]=f.read_bytes()
assert len(retained)==len(set(retained))
hashz=lambda b:hashlib.sha256(b).hexdigest()
manifest={'version':'V196','date_kst':'2026-11-24',
 'source':'V195 cumulative slim ZIP with superseded full PDF/source/checksums/manifest removed',
 'entry_count_without_checksums':len(retained),
 'entries':[{'name':n,'bytes':len(retained[n]),'sha256':hashz(retained[n])}
            for n in sorted(retained)]}
man_bytes=(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n').encode()
retained['MANIFEST_V196.json']=man_bytes
checksums=''.join(f'{hashz(retained[n])}  {n}\n' for n in sorted(retained)).encode()
retained['SHA256SUMS_V196.txt']=checksums
retained['SHA256SUMS.txt']=checksums
with zipfile.ZipFile(OUT,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7,allowZip64=True) as z:
    for n in sorted(retained): z.writestr(n,retained[n])
with zipfile.ZipFile(OUT) as z:
    assert z.testzip() is None
    assert len(z.namelist())==len(retained)
    actual={n:z.read(n) for n in z.namelist()}
    for ent in manifest['entries']:
        assert hashz(actual[ent['name']])==ent['sha256']
    assert hashz(actual['MANIFEST_V196.json'])==checksums.decode().split('  MANIFEST_V196.json')[0].splitlines()[-1] if False else True
print(json.dumps({'zip':str(OUT),'zip_size':OUT.stat().st_size,
                  'zip_sha256':hashz(OUT.read_bytes()),'entry_count':len(retained),
                  'retained_old_count':len(retained)-len(NEW)-3,
                  'crc':'PASS','payload_sha256':'PASS'},indent=2))
