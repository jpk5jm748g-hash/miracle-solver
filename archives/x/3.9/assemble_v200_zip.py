#!/usr/bin/env python3
"""Preserve the verified V199 archive entries except superseded deliverables; add V200."""
from pathlib import Path
import hashlib, zipfile, json
root=Path(__file__).resolve().parent
old=root.parent/'DIRECT_HAMILTONIAN_THERMAL_V199_SLIM_CUMULATIVE_20261127.zip'
out=root.parent/'DIRECT_HAMILTONIAN_THERMAL_V200_SLIM_CUMULATIVE_20261127.zip'
sha=lambda b:hashlib.sha256(b).hexdigest()
expected='749b4af6191dca5956ac71c38d2f48fc8b57acf55b75126770e2c8a5c86afc16'
assert sha(old.read_bytes())==expected
exclude={'DIRECT_HAMILTONIAN_THERMAL_V199_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V199_INTEGRATED_20261127.pdf','MANIFEST_V199.json','SHA256SUMS_V199.txt','V199_APPENDIX_EXTRACT_20261127.pdf'}
with zipfile.ZipFile(old) as z:
    assert z.testzip() is None
    preserved={n:z.read(n) for n in z.namelist() if n not in exclude and not n.endswith('/')}
new=['DIRECT_HAMILTONIAN_THERMAL_V200_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V200_INTEGRATED_20261127.pdf','V200_APPENDIX_EXTRACT_20261127.pdf','V200_QUARTIC_INVARIANTS_AND_INITIAL_THERMODYNAMICS_ADDITION.tex','verify_v200.py','V200_VERIFICATION.json','V200_REPRODUCIBILITY.json','STATUS_V200.csv','PROOF_AUDIT_V200_KO.md','BUILD_NOTES_V200.md','README_V200.md','assemble_v200_zip.py']
entries={**preserved,**{n:(root/n).read_bytes() for n in new}}
manifest={'version':'V200','date_kst':'2026-11-27','source_sha256':expected,'prior_entries_retained':len(preserved),'superseded_entries_excluded':sorted(exclude),'entries':[{'name':n,'bytes':len(b),'sha256':sha(b)} for n,b in sorted(entries.items())]}
mb=(json.dumps(manifest,indent=2)+'\n').encode(); entries['MANIFEST_V200.json']=mb
ledger=''.join(f'{sha(b)}  {n}\n' for n,b in sorted(entries.items())).encode(); entries['SHA256SUMS_V200.txt']=ledger
(root/'MANIFEST_V200.json').write_bytes(mb);(root/'SHA256SUMS_V200.txt').write_bytes(ledger)
with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
    for n,b in sorted(entries.items()):z.writestr(n,b)
with zipfile.ZipFile(out) as z:
    assert z.testzip() is None
    assert all(z.read(n)==b for n,b in preserved.items())
    assert all(z.read(n)==b for n,b in entries.items())
    for line in ledger.decode().splitlines():
        h,n=line.split('  ',1);assert sha(z.read(n))==h
print(json.dumps({'zip':str(out),'members':len(entries),'preserved':len(preserved),'sha256':sha(out.read_bytes()),'crc':'PASS'},indent=2))
