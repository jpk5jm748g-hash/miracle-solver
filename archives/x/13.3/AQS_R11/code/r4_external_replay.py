"""Download public data with checksum, aggregate real 51-ion Z shots, and run QuTiP comparison.
Network / QuTiP required only for these external steps. Results were independently
executed in Deepnote; local archived summaries are verified by r4_check_external.py.
"""
import json, hashlib, io, zipfile, math
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from scipy.io import loadmat
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'
BASE='https://zenodo.org/records/17750419/files/'

def get_checked(name,md5,path):
    raw=path.read_bytes() if path.exists() else urlopen(BASE+name+'?download=1',timeout=60).read()
    assert hashlib.md5(raw).hexdigest()==md5
    return raw

def experiment(path):
    raw=get_checked('NeelDataZ51.zip','2dbb0f66caa9efe7039772a367b472ed',path)
    readme=get_checked('ReadMe.txt','88b46da9ca86628a5194d68d640b1bd9',path.parent/'ReadMe.txt')
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        d=loadmat(io.BytesIO(z.read('DataHL51IonmeasType14Base3.mat')),simplify_cells=True)['dataT']
    assert len(d)==20
    n=51; mask=sum(1<<i for i in range(0,n,2)); rows=[]; batch_rows=[]
    for t in range(11):
        tot=[0]*5
        for k,b in enumerate(d):
            assert b.shape==(11,51) and b[t,0]==1000*t
            bc=[0]*5
            for x in b[t,1:]:
                assert np.isfinite(x) and 0<=x<2**n and x==int(x)
                x=int(x); bit=lambda j:(x>>j)&1
                bc[0]+=n-2*(x^mask).bit_count(); bc[1]+=n-2*x.bit_count()
                bc[2]+=1-2*bit(25)
                bc[3]+=sum((1-2*bit(i))*(1-2*bit(i+1)) for i in range(n-1))
                bc[4]+=int(x==mask)
            batch_rows.append([t,k,*bc]); tot=[a+b for a,b in zip(tot,bc)]
        rows.append([t,1000,*tot])
    return {'source_doi':'10.5281/zenodo.17750419','file':'NeelDataZ51.zip','md5':hashlib.md5(raw).hexdigest(),'sha256':hashlib.sha256(raw).hexdigest(),'n_ions':n,'shots':11000,'columns':['time_ms','shots','staggered_sum','magnetization_sum','center_z_sum','nearest_neighbor_zz_sum','exact_neel_count'],'rows':rows,'batch_count':len(batch_rows),'batch_columns':['time_ms','batch_0_based','staggered_sum','magnetization_sum','center_z_sum','nearest_neighbor_zz_sum','exact_neel_count'],'batch_staggered_sums':[[r[2] for r in batch_rows if r[0]==t] for t in range(11)],'staggered_mask':mask}

def qutip_check():
    import qutip as qt
    pa={'I':qt.qeye(2),'X':qt.sigmax(),'Y':qt.sigmay(),'Z':qt.sigmaz()}
    words=['XIII','IXII','IIXI','IIIX','ZZII','IZZI','IIZZ']; h=[.19,-.16,.11,.21,.20,-.18,.14]
    H=sum(a*qt.tensor([pa[c] for c in w]) for a,w in zip(h,words))
    psi=qt.tensor([qt.basis(2,0)]*4); A=qt.tensor([pa[c] for c in 'ZIII']);times=np.linspace(0,1,11)
    qs=qt.sesolve(H,psi,times,e_ops=[A],options={'atol':1e-11,'rtol':1e-11}).expect[0]
    v=psi.full().ravel(); refs=[float(np.vdot(x,A.full()@x).real) for t in times for x in [expm(-1j*t*H.full())@v]]
    err=float(np.max(np.abs(qs-refs))); assert err<1e-8
    return {'version':qt.__version__,'times':times.tolist(),'values':list(map(float,qs)),'scipy':refs,'max_abs_error':err}
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--experiment',action='store_true');p.add_argument('--qutip',action='store_true');p.add_argument('--raw',type=Path,default=DATA/'NeelDataZ51.zip');args=p.parse_args()
    if args.experiment: print(json.dumps(experiment(args.raw),indent=2))
    if args.qutip: print(json.dumps(qutip_check(),indent=2))
