"""Verify archive integrity and rerun prior generic algebra tests, in a temporary directory."""
from pathlib import Path
import hashlib, shutil, tempfile, zipfile, subprocess, sys, json
root=Path(__file__).resolve().parent

def check(directory):
    entries=(directory/'SHA256SUMS.txt').read_text().splitlines()
    for line in entries:
        expected, relative=line.split(maxsplit=1)
        relative=relative.lstrip('*')
        actual=hashlib.sha256((directory/relative).read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError(f'Hash mismatch: {relative}')
    return len(entries)

with tempfile.TemporaryDirectory() as td:
    r8=Path(td)/'R8'
    shutil.copytree(root/'prior_R8',r8)
    n8=check(r8)
    with zipfile.ZipFile(r8/'URANIUM_R7_FINAL_AUDIT_20261204.zip') as z:
        z.extractall(td)
    r7=Path(td)/'URANIUM_R7_FINAL_AUDIT'
    n7=check(r7)
    for n in range(1,8):
        subprocess.run([sys.executable,f'verify_r{n}.py'],cwd=r7,check=True,stdout=subprocess.DEVNULL)
    subprocess.run([sys.executable,'verify_r8.py'],cwd=r8,check=True,stdout=subprocess.DEVNULL)
    assert check(r7)==n7 and check(r8)==n8
    print(json.dumps({'scope':'Archive integrity and generic finite arithmetic regressions; no physical simulation','R7_manifest':n7,'R8_manifest':n8,'prior_verifiers_passed':8,'hashes_unchanged_after_rerun':True,'python_version':sys.version.split()[0]},indent=2))
