"""Optional source retrieval and exact git-blob SHA checks; network required.
Not executed in this build: decoded source contents were audited via GitHub connector.
"""
from pathlib import Path
import csv, hashlib, json, io, urllib.request
from fractions import Fraction
p=json.load(open('r7_provenance.json'))
repo=p['source_repo'].split('github.com/')[1]
files={}
for name,sha in p['blobs'].items():
    # GitHub raw by blob SHA is not a commit ref. Retrieve from main and reject drift.
    url=f'https://raw.githubusercontent.com/{repo}/main/{name}'
    b=urllib.request.urlopen(url,timeout=30).read()
    actual=hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest();assert actual==sha,(name,actual,sha)
    files[name]=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    Path('source_'+name).write_bytes(b)
D={}
for r in files['Goforthetal_MapAssay_2017-2020.csv']:
    D.setdefault((r['turtle.id'],r['year']),{})[r['field.type']]=(Fraction(r['mean.duration']),r['field'])
sign=lambda a:(a>0)-(a<0)
mismatch=[];large=0;labels=0
for r in files['Goforthetal_MapAssay_PercentChange_allyears.csv']:
    key=r['turtle.id'],r['year']; R,U=D[key]['rewarded field'],D[key]['unrewarded field']; v=Fraction(r['percent.change']); q=100*(R[0]-U[0])/U[0]
    if sign(q)!=sign(v):mismatch.append(':'.join(key))
    large+=abs(v-q)>1;labels+=r['rewarded.field'].replace(' ','')!=R[1].replace(' ','')
assert len(mismatch)==9 and large==51 and labels==0
print(json.dumps(dict(sign_mismatches=mismatch,over_1pp=large,normalized_reward_label_mismatch=labels),indent=2))
