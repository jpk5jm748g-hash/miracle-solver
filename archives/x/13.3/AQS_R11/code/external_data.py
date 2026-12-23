"""Fetch source data only on a network-enabled machine; verify published MD5.
No external data have been downloaded or analyzed in R1.
"""
from pathlib import Path
from urllib.request import urlopen
import hashlib,zipfile,io,json
from scipy.io import whosmat
ROOT=Path(__file__).resolve().parents[1]
FILES={'NeelDataZ51.zip':'2dbb0f66caa9efe7039772a367b472ed','DataHLBicL51Ions.zip':'c130a911c71a297dbfbeb7305cd6ec36','state1_2.zip':'c5e9a4fd4bb0919ae6b71278e8209bee'}
if __name__=='__main__':
    out=ROOT/'data'/'external';out.mkdir(exist_ok=True)
    for name,md5 in FILES.items():
        url=f'https://zenodo.org/records/17750419/files/{name}?download=1'
        raw=urlopen(url,timeout=60).read();assert hashlib.md5(raw).hexdigest()==md5
        (out/name).write_bytes(raw)
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            for member in z.namelist():
                if member.lower().endswith('.mat'):
                    try: print(name,member,whosmat(io.BytesIO(z.read(member))))
                    except (NotImplementedError,ValueError) as exc: print(name,member,'MAT format needs alternate reader:',exc)
