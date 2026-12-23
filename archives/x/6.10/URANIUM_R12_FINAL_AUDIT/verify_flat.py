"""Check flattened archive and reproduce generic arithmetic checks."""
from pathlib import Path
import hashlib, subprocess, sys, json
root=Path(__file__).resolve().parent
entries=(root/'SHA256SUMS.txt').read_text().splitlines()
for line in entries:
    h,n=line.split(maxsplit=1)
    assert hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
count=0
for n in [1,2,3,4,5,6,7,8,10,11]:
    release=7 if n<=7 else n
    folder=root/f'R{release}'
    result=subprocess.run([sys.executable,f'verify_r{n}.py'],cwd=folder,check=True,capture_output=True)
    assert result.stdout==(folder/f'verification_r{n}.json').read_bytes(),n
    count+=1
for line in entries:
    h,n=line.split(maxsplit=1)
    assert hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
print(json.dumps({'manifest_entries':len(entries),'arithmetic_scripts_reproduced':count,'historical_R9_wrapper':'replaced by flat manifest check; original retained','result':'PASS'},indent=2))
