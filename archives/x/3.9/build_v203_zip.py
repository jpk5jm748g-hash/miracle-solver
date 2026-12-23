from pathlib import Path
import hashlib, json, zipfile
root=Path(__file__).resolve().parent
base=root.parent/'DIRECT_HAMILTONIAN_THERMAL_V202_SLIM_CUMULATIVE_20261130.zip'
out=root.parent/'DIRECT_HAMILTONIAN_THERMAL_V203_SLIM_CUMULATIVE_20261201.zip'
sha=lambda b:hashlib.sha256(b).hexdigest()
basehash=sha(base.read_bytes())
assert basehash=='419b0eb630bd7527037fc9b9ddf531149c9ae46a990beee10c33e328b3ef5bf6'
exclude={'DIRECT_HAMILTONIAN_THERMAL_V202_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V202_INTEGRATED_20261130.pdf','MANIFEST_V202.json','SHA256SUMS_V202.txt','V202_APPENDIX_EXTRACT_20261130.pdf'}
new=['DIRECT_HAMILTONIAN_THERMAL_V203_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V203_INTEGRATED_20261201.pdf','V203_FIXED_RANK_CLOSURE_AND_PATH_ENTROPY_ADDITION.tex','V203_APPENDIX_EXTRACT_20261201.pdf','verify_v203.py','V203_VERIFICATION.json','V203_REPRODUCIBILITY.json','BUILD_NOTES_V203.md','PROOF_AUDIT_V203_KO.md','STATUS_V203.csv','README_V203.md','build_v203_zip.py']
with zipfile.ZipFile(base) as z:
    assert z.testzip() is None
    retained={name:z.read(name) for name in z.namelist() if not name.endswith('/') and name not in exclude}
    for name in retained: assert (root/name).read_bytes()==retained[name],name
    orig_count=len(z.namelist())
files=dict(retained)
for name in new: files[name]=(root/name).read_bytes()
entries=[{'name':n,'bytes':len(b),'sha256':sha(b)} for n,b in sorted(files.items())]
manifest={'version':'V203','date_kst':'2026-12-01','source_sha256':basehash,'prior_entries_retained':len(retained),'superseded_entries_excluded':sorted(exclude),'entries':entries}
files['MANIFEST_V203.json']=(json.dumps(manifest,indent=2)+'\n').encode()
files['SHA256SUMS_V203.txt']=''.join(sha(b)+'  '+n+'\n' for n,b in sorted(files.items())).encode()
for name in ('MANIFEST_V203.json','SHA256SUMS_V203.txt'): (root/name).write_bytes(files[name])
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
    for n,b in sorted(files.items()): z.writestr(n,b)
with zipfile.ZipFile(out) as z:
    assert z.testzip() is None
    for n,b in files.items(): assert sha(z.read(n))==sha(b)
print(json.dumps({'prior_count':orig_count,'retained':len(retained),'files':len(files),'sha256':sha(out.read_bytes()),'bytes':out.stat().st_size},indent=2))
