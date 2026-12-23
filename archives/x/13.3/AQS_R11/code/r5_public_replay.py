#!/usr/bin/env python3
"""Public CC-BY data audit; needs network, NumPy and SciPy.
Source: Joshi et al., https://doi.org/10.5281/zenodo.17750419.
The exact executed workflow is pinned in data/r5_github_results.json.
This equivalent local replay compares all returned aggregate coordinates.
No state/measurement axes are invented for the numbered settings.
"""
import urllib.request,hashlib,zipfile,io,json,re
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.io import loadmat
D=json.loads((Path(__file__).resolve().parents[1]/'data/r5_github_results.json').read_text())
base=D['source']+'/files/'
def get(name):
    ref=next(r for r in D['sources'] if r['file']==name)
    raw=urllib.request.urlopen(base+name+'?download=1',timeout=60).read()
    assert hashlib.md5(raw).hexdigest()==ref['md5'] and hashlib.sha256(raw).hexdigest()==ref['sha256']
    if 'bytes' in ref: assert len(raw)==ref['bytes']
    return zipfile.ZipFile(io.BytesIO(raw)) if name.endswith('.zip') else raw

def arr(z,m):return loadmat(io.BytesIO(z.read(m)),simplify_cells=True)['dataT']
def check(x,n):
    assert np.isfinite(x).all() and (x>=0).all() and (x<2**n).all() and (x==np.floor(x)).all()
    return x.astype(np.uint64)
def ones(x):return sum(int(i).bit_count() for i in x.ravel())
get('ReadMe.txt')
z=get('DataHLBicL51Ions.zip'); rows=[]
for m in z.namelist():
    match=re.search(r'Ions([0-9]+)\.mat$',m)
    if not match:continue
    t=int(match[1]);blocks=arr(z,m);counts=Counter();sums=Counter()
    for a in blocks:
        assert a.ndim==2 and a.shape[1]==51 and (a[:,0]==np.floor(a[:,0])).all()
        for row in a:
            k=int(row[0]);x=check(row[1:],51);counts[k]+=x.size;sums[k]+=ones(x)
    assert sorted(counts)==list(range(1,201));hist=Counter(counts.values());assert set(hist)<= {200,250,300}
    rows.append([t,len(blocks),sum(counts.values()),sum(sums.values()),hist[200],hist[250],hist[300]])
assert sorted(rows)==D['ion51']
z=get('state1_2.zip'); counts=Counter();sums=Counter();files=Counter()
for m in z.namelist():
    match=re.search(r'(state[12])/DataHLRU[0-9]+\.mat$',m)
    if not match:continue
    state=match[1];files[state]+=1
    for a in arr(z,m):
        for row in a:
            t=int(row[0]);x=check(row[1:],10);counts[state,t]+=x.size;sums[state,t]+=ones(x)
for state,ref in D['ion10'].items():
    assert files[state]==ref['files']
    for t,y in zip(D['ion10_time_us'],ref['ones']):assert counts[state,t]==ref['shots_per_time'] and sums[state,t]==y
z=get('NeelDataZ51.zip');blocks=arr(z,'DataHL51IonmeasType14Base3.mat');mask=sum(1<<i for i in range(0,51,2));assert len(blocks)==20
for t in range(11):
    h=Counter();s=[0]*5;batch=[]
    for a in blocks:
        assert a.shape==(11,51) and a[t,0]==1000*t
        q=0
        for xx in check(a[t,1:],51):
            x=int(xx);k=x.bit_count();h[str(k)]+=1;q+=k!=26
            s[0]+=51-2*(x^mask).bit_count();s[1]+=51-2*k;s[2]+=1-2*((x>>25)&1)
            s[3]+=50-2*((x^(x>>1))&((1<<50)-1)).bit_count();s[4]+=x==mask
        batch.append(q)
    assert dict(h)==D['neel_charge_hist'][t] and s==D['neel_r4_sums'][t] and batch==D['neel_outside_by_batch'][t]
print('All four public source hashes and all recorded aggregate coordinates match.')
