#!/usr/bin/env python3
from pathlib import Path
import hashlib,json,zipfile,sys
root=Path(__file__).resolve().parent
base=root.parent/'DIRECT_HAMILTONIAN_THERMAL_V201_SLIM_CUMULATIVE_20261128.zip'
assert hashlib.sha256(base.read_bytes()).hexdigest()=='f975fa11b4028af5040d603d3d5e2f3291ed9e39e018852bb3c06c795f607539'
exclude={'DIRECT_HAMILTONIAN_THERMAL_V201_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V201_INTEGRATED_20261128.pdf','MANIFEST_V201.json','SHA256SUMS_V201.txt','V201_APPENDIX_EXTRACT_20261128.pdf'}
added=['DIRECT_HAMILTONIAN_THERMAL_V202_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V202_INTEGRATED_20261130.pdf','V202_APPENDIX_EXTRACT_20261130.pdf','V202_RANK_ONE_OBSTRUCTION_AND_ENTROPY_ADMISSIBILITY_ADDITION.tex','PROOF_AUDIT_V202_KO.md','README_V202.md','STATUS_V202.csv','verify_v202.py','V202_VERIFICATION.json','V202_REPRODUCIBILITY.json','BUILD_NOTES_V202.md','build_v202_zip.py']
with zipfile.ZipFile(base) as z:
    assert z.testzip() is None
    retain={n:z.read(n) for n in z.namelist() if n not in exclude and not n.endswith('/')}
for n,b in retain.items(): assert (root/n).read_bytes()==b,n
files=dict(retain);files.update({n:(root/n).read_bytes() for n in added})
entries=[{'name':n,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()} for n,b in sorted(files.items())]
manifest={'version':'V202','date_kst':'2026-11-30','source_sha256':hashlib.sha256(base.read_bytes()).hexdigest(),'prior_entries_retained':len(retain),'superseded_entries_excluded':sorted(exclude),'entries':entries}
(root/'MANIFEST_V202.json').write_text(json.dumps(manifest,indent=2)+'\n')
(root/'SHA256SUMS_V202.txt').write_text(''.join(f"{a['sha256']}  {a['name']}\n" for a in entries))
files.update({n:(root/n).read_bytes() for n in ('MANIFEST_V202.json','SHA256SUMS_V202.txt')})
out=Path(sys.argv[1]) if len(sys.argv)>1 else root.parent/'DIRECT_HAMILTONIAN_THERMAL_V202_SLIM_CUMULATIVE_20261130.zip'
with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
    for n,b in sorted(files.items()): z.writestr(n,b)
with zipfile.ZipFile(out) as z:
    assert z.testzip() is None
    assert len(z.namelist())==len(files)
    for e in entries: assert hashlib.sha256(z.read(e['name'])).hexdigest()==e['sha256']
print(json.dumps({'zip':str(out),'files':len(files),'prior_retained':len(retain),'payload_hashes':len(entries),'bytes':out.stat().st_size,'sha256':hashlib.sha256(out.read_bytes()).hexdigest()},indent=2))
