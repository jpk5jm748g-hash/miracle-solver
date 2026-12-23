#!/usr/bin/env python3
"""Build the R62 slim cumulative archive, with content-wise hashes."""
from pathlib import Path
import hashlib, shutil, zipfile, json
ROOT=Path('/mnt/data')
BUILD=ROOT/'qpcp_r62_build'
STAGE=ROOT/'qpcp_r62_stage'
STAGE.mkdir(parents=True,exist_ok=True)
for p in STAGE.iterdir():
    if p.is_file():p.unlink()
DROP={
 'QPCP_GTSM_R61_CUMULATIVE_20261122.tex',
 'QPCP_GTSM_R61_CUMULATIVE_20261122.pdf',
 'QPCP_R61_MAIN_20261122.tex',
 'QPCP_R61_MAIN_20261122.pdf',
 'R61_INTERNAL_SHA256.txt',
 'README_R61.md',
}
with zipfile.ZipFile(ROOT/'QPCP_GTSM_R61_SLIM_CUMULATIVE_20261122.zip') as z:
    for name in z.namelist():
        if name in DROP or name.endswith('/'):continue
        # whitelist names of existing archive, never carry build intermediates
        dest=STAGE/name
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.write_bytes(z.read(name))
ADD=[
'QPCP_GTSM_R62_CUMULATIVE_20261124.pdf',
'QPCP_GTSM_R62_CUMULATIVE_20261124.tex',
'QPCP_R62_MAIN_20261124.pdf',
'QPCP_R62_MAIN_20261124.tex',
'R62_ADDITION.tex','R62_MAIN_ADDITION.tex','verify_r62.py',
'R62_FINITE_CHECKS.json','R62_PROOF_LEDGER.md','README_R62.md',
'R62_REPRODUCTION_AUDIT.json','package_r62.py',
]
for name in ADD:
    path=BUILD/name
    if path.exists():shutil.copy2(path,STAGE/name)
    else:
        if name!='R62_REPRODUCTION_AUDIT.json':raise FileNotFoundError(path)
# Manifest is generated after optional audit is present
sha=STAGE/'R62_INTERNAL_SHA256.txt'
with sha.open('w') as file:
    for p in sorted(STAGE.iterdir(),key=lambda p:p.name):
        if p.is_file() and p.name!=sha.name:
            file.write(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.name+'\n')
zip_path=ROOT/'QPCP_GTSM_R62_SLIM_CUMULATIVE_20261124.zip'
with zipfile.ZipFile(zip_path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=8) as z:
    for p in sorted(STAGE.iterdir(),key=lambda p:p.name):
        if p.is_file():z.write(p,p.name)
with zipfile.ZipFile(zip_path) as z:
    assert z.testzip() is None
    for line in z.read(sha.name).decode().splitlines():
        h,n=line.split('  ',1)
        assert hashlib.sha256(z.read(n)).hexdigest()==h,(n,h)
print('R62_ZIP_OK',len(zipfile.ZipFile(zip_path).namelist()),'files',zip_path.stat().st_size,'bytes')
