#!/usr/bin/env python3
"""Offline primary-source provenance check. Supply the actual 4TU data.zip.
No download and no assertion that the archive has been obtained.
"""
import hashlib, json, pathlib, sys, tempfile, zipfile
from verify_r04 import raw_audit
EXPECTED_MD5='342f29f8288c46575818acd2acebd535'
EXPECTED_BLOB='6dc3c74459d9186012ecb461c12b805acc3e88c7'
def audit(path):
    b=pathlib.Path(path).read_bytes()
    md5=hashlib.md5(b).hexdigest()
    if len(b)!=152913 or md5!=EXPECTED_MD5:raise ValueError('archive does not match 4TU deposit length and MD5')
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None:raise ValueError('ZIP CRC failed')
        files=[i for i in z.infolist() if pathlib.PurePosixPath(i.filename).name=='bell_open_data.txt' and not i.is_dir()]
        if len(files)!=1:raise ValueError('expected one raw text member')
        if files[0].file_size>10_000_000:raise ValueError('unexpected member size')
        raw=z.read(files[0])
    blob=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
    report={'archive_md5':md5,'archive_sha256':hashlib.sha256(b).hexdigest(),'raw_sha256':hashlib.sha256(raw).hexdigest(),'raw_blob_sha':blob,'mirror_blob_match':blob==EXPECTED_BLOB}
    if blob!=EXPECTED_BLOB:
        # An EOL-only match is separate from byte equality.
        crlf=raw.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n');lf=raw.replace(b'\r\n',b'\n')
        report['eol_normalized_match']=any(hashlib.sha1(b'blob '+str(len(x)).encode()+b'\0'+x).hexdigest()==EXPECTED_BLOB for x in [crlf,lf])
        return report
    with tempfile.TemporaryDirectory() as td:
        f=pathlib.Path(td)/'raw.txt';f.write_bytes(raw);report['raw_audit']=raw_audit(f)
    return report
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('usage: python audit_official_r05.py data.zip')
    print(json.dumps(audit(sys.argv[1]),indent=2))
