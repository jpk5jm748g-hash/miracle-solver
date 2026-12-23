"""Audit file integrity only; no physical computation or prior script execution."""
from pathlib import Path
import hashlib, json, sys, zipfile
root = Path(__file__).resolve().parent
manifest = root / 'SHA256SUMS_R12.txt'
entries = {}
for line in manifest.read_text(encoding='utf-8').splitlines():
    h, n = line.split(maxsplit=1)
    assert n not in entries, n
    entries[n] = h
actual = {p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file() and p != manifest}
assert actual == entries.keys(), {'missing': sorted(entries.keys()-actual), 'extra': sorted(actual-entries.keys())}
for name, expected in entries.items():
    assert hashlib.sha256((root/name).read_bytes()).hexdigest() == expected, name
result = {'complete_manifest_entries': len(entries), 'integrity': 'PASS', 'nested_zips': sum(n.lower().endswith('.zip') for n in actual)}
if len(sys.argv)>1:
    prior = Path(sys.argv[1])
    with zipfile.ZipFile(prior) as z:
        assert z.testzip() is None
        n = 0
        for info in z.infolist():
            if info.is_dir(): continue
            relative = info.filename.split('/',1)[1]
            assert (root/relative).read_bytes() == z.read(info), relative
            n += 1
    result['original_members_byte_identical'] = n
print(json.dumps(result,indent=2))
