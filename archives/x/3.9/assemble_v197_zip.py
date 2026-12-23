#!/usr/bin/env python3
"""Build the V197 cumulative slim archive from V196 and the new outputs."""
from pathlib import Path
import zipfile,json,hashlib
base=Path('/mnt/data/DIRECT_HAMILTONIAN_THERMAL_V196_SLIM_CUMULATIVE_20261124.zip')
work=Path(__file__).resolve().parent
out=Path('/mnt/data/DIRECT_HAMILTONIAN_THERMAL_V197_SLIM_CUMULATIVE_20261124.zip')
sha=lambda b:hashlib.sha256(b).hexdigest()
drop={'DIRECT_HAMILTONIAN_THERMAL_V196_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V196_INTEGRATED_20261124.pdf','MANIFEST_V196.json','SHA256SUMS_V196.txt','SHA256SUMS.txt','V196_APPENDIX_EXTRACT_20261124.pdf'}
new=['DIRECT_HAMILTONIAN_THERMAL_V197_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V197_INTEGRATED_20261124.pdf','V197_TRUE_CURRENT_MORI_BULK_TRANSFER_ADDITION.tex','V197_APPENDIX_EXTRACT_20261124.pdf','verify_v197.py','V197_VERIFICATION.json','PROOF_AUDIT_V197_KO.md','README_V197.md','STATUS_V197.csv','BUILD_NOTES_V197.md','assemble_v197_zip.py','V197_REPRODUCIBILITY.json']
with zipfile.ZipFile(base) as z:
    assert z.testzip() is None
    data={n:z.read(n) for n in z.namelist() if not n.endswith('/') and n not in drop}
retained=len(data)
for n in new: data[n]=(work/n).read_bytes()
manifest={'version':'V197','date_kst':'2026-11-24','source_sha256':sha(base.read_bytes()),'prior_entries_retained':retained,'entries':[{'name':n,'bytes':len(b),'sha256':sha(b)} for n,b in sorted(data.items())]}
data['MANIFEST_V197.json']=(json.dumps(manifest,indent=2)+'\n').encode()
ledger=''.join(f'{sha(b)}  {n}\n' for n,b in sorted(data.items())).encode()
data['SHA256SUMS_V197.txt']=ledger
data['SHA256SUMS.txt']=ledger
with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for n,b in sorted(data.items()): z.writestr(n,b)
with zipfile.ZipFile(out) as z:
    assert z.testzip() is None
    for line in ledger.decode().splitlines():
        h,n=line.split('  ',1); assert sha(z.read(n))==h,n
    assert len(z.namelist())==len(data)
    with zipfile.ZipFile(base) as old:
        assert all(old.read(n)==z.read(n) for n in old.namelist() if n not in drop and not n.endswith('/'))
result={'zip':str(out),'bytes':out.stat().st_size,'sha256':sha(out.read_bytes()),'entries':len(data),'prior_entries_retained':retained,'sha256_ledger_entries':len(ledger.decode().splitlines()),'CRC':'PASS'}
print(json.dumps(result,indent=2))
