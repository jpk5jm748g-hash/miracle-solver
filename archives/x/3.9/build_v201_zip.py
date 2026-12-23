#!/usr/bin/env python3
from pathlib import Path
import hashlib,json,zipfile,sys
root=Path(__file__).resolve().parent
base=root.parent/'DIRECT_HAMILTONIAN_THERMAL_V200_SLIM_CUMULATIVE_20261127.zip'
assert hashlib.sha256(base.read_bytes()).hexdigest()=='be9f98d673eef9365ec6a2335d8a5d6cb56b36c24d137adeb4de516f34647614'
exclude={'DIRECT_HAMILTONIAN_THERMAL_V200_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V200_INTEGRATED_20261127.pdf','MANIFEST_V200.json','SHA256SUMS_V200.txt','V200_APPENDIX_EXTRACT_20261127.pdf'}
added=['DIRECT_HAMILTONIAN_THERMAL_V201_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V201_INTEGRATED_20261128.pdf','V201_APPENDIX_EXTRACT_20261128.pdf','V201_ALL_ORDER_CORRECTORS_STATIC_LOCALITY_ADDITION.tex','PROOF_AUDIT_V201_KO.md','README_V201.md','STATUS_V201.csv','verify_v201.py','V201_VERIFICATION.json','V201_REPRODUCIBILITY.json','BUILD_NOTES_V201.md','build_v201_zip.py']
with zipfile.ZipFile(base) as z:
    assert z.testzip() is None
    retain={n:z.read(n) for n in z.namelist() if n not in exclude and not n.endswith('/')}
for n,b in retain.items(): assert (root/n).read_bytes()==b,n
files=dict(retain);files.update({n:(root/n).read_bytes() for n in added})
entries=[{'name':n,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()} for n,b in sorted(files.items())]
manifest={'version':'V201','date_kst':'2026-11-28','source_sha256':hashlib.sha256(base.read_bytes()).hexdigest(),'prior_entries_retained':len(retain),'superseded_entries_excluded':sorted(exclude),'entries':entries}
(root/'MANIFEST_V201.json').write_text(json.dumps(manifest,indent=2)+'\n')
(root/'SHA256SUMS_V201.txt').write_text(''.join(f"{a['sha256']}  {a['name']}\n" for a in entries))
files.update({n:(root/n).read_bytes() for n in ('MANIFEST_V201.json','SHA256SUMS_V201.txt')})
out=Path(sys.argv[1]) if len(sys.argv)>1 else root.parent/'DIRECT_HAMILTONIAN_THERMAL_V201_SLIM_CUMULATIVE_20261128.zip'
with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
    for n,b in sorted(files.items()): z.writestr(n,b)
with zipfile.ZipFile(out) as z:
    assert z.testzip() is None
    assert len(z.namelist())==len(files)
    for e in entries: assert hashlib.sha256(z.read(e['name'])).hexdigest()==e['sha256']
print(json.dumps({'zip':str(out),'files':len(files),'prior_retained':len(retain),'payload_hashes':len(entries),'bytes':out.stat().st_size,'sha256':hashlib.sha256(out.read_bytes()).hexdigest()},indent=2))
