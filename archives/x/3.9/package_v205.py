from pathlib import Path
import hashlib, json, zipfile
ROOT=Path(__file__).resolve().parent
BASE=ROOT.parent/'DIRECT_HAMILTONIAN_THERMAL_V203_SLIM_CUMULATIVE_20261201.zip'
OUT=ROOT.parent/'DIRECT_HAMILTONIAN_THERMAL_V205_SLIM_CUMULATIVE_20261202.zip'
sha=lambda x:hashlib.sha256(x).hexdigest()
exclude={'DIRECT_HAMILTONIAN_THERMAL_V203_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V203_INTEGRATED_20261201.pdf','MANIFEST_V203.json','SHA256SUMS_V203.txt','V203_APPENDIX_EXTRACT_20261201.pdf'}
new=['DIRECT_HAMILTONIAN_THERMAL_V205_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V205_INTEGRATED_20261202.pdf','V204_IMMUTABLE_APPENDIX_20261202.pdf','V205_JOINT_ENERGY_LIOUVILLE_POLYNOMIAL_CORE_ADDITION.tex','V205_APPENDIX_EXTRACT_20261202.pdf','verify_v205.py','V205_VERIFICATION.json','V205_REPRODUCIBILITY.json','PROOF_AUDIT_V205_KO.md','STATUS_V205.csv','README_V205.md','BUILD_NOTES_V205.md','package_v205.py']
with zipfile.ZipFile(BASE) as z:
    assert z.testzip() is None
    manifest=json.loads(z.read('MANIFEST_V203.json'))
    for item in manifest['entries']:
        data=z.read(item['name']);assert len(data)==item['bytes'] and sha(data)==item['sha256']
    old={i.filename:z.read(i.filename) for i in z.infolist() if not i.is_dir() and i.filename not in exclude}
    print('prior manifest verified:',len(manifest['entries']))
for name,data in old.items():assert (ROOT/name).read_bytes()==data,name
entries=old|{name:(ROOT/name).read_bytes() for name in new}
manifest={'version':'V205','date_kst':'2026-12-02','base_zip_sha256':sha(BASE.read_bytes()),'prior_entries_retained':len(old),'superseded_entries_excluded':sorted(exclude),'V204_source_provenance':'Actual original V204 proof PDF included byte-identically; editable V204 source and verification code unavailable.','entries':[{'name':name,'bytes':len(data),'sha256':sha(data)} for name,data in sorted(entries.items())]}
entries['MANIFEST_V205.json']=(json.dumps(manifest,indent=2)+'\n').encode()
entries['SHA256SUMS_V205.txt']=''.join(f'{sha(data)}  {name}\n' for name,data in sorted(entries.items())).encode()
with zipfile.ZipFile(OUT,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
    for name,data in sorted(entries.items()):z.writestr(name,data)
with zipfile.ZipFile(OUT) as z:
    assert z.testzip() is None
    assert len(z.namelist())==len(entries)
    for name,data in entries.items():assert z.read(name)==data
    for i in manifest['entries']:assert sha(z.read(i['name']))==i['sha256']
    print('retained:',len(old),'files:',len(entries),'manifest items:',len(manifest['entries']))
print(OUT,OUT.stat().st_size,sha(OUT.read_bytes()))
