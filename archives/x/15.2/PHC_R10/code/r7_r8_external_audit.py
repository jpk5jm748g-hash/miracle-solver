#!/usr/bin/env python3
"""Audit raw external solver archives plus exact rank-one SDP witness.
R7 6/8 DDA rows are transcribed from the retrieved GitHub job log, not rerun.
R8 10/12 rows are extracted from actual downloaded CrossSec files.
"""
from pathlib import Path
from fractions import Fraction as F
from zipfile import ZipFile
import hashlib,json,re,math
ROOT=Path(__file__).resolve().parents[1]; raw=ROOT/'R7_R8/raw'
expected={'au-reference-outputs.zip':'f5e92ad85f907109f0b95c3bd17ae9c66495f126e6056c37e2dc220120d9e1b7','periodic-optics-reference.zip':'d000bee124aa7e40f213f05bdd0abdda5d1e8fec0e8e1f4a41bc7560dd975cd1','fine-grid-geometry-reference.zip':'1d7c2c059f41fe8d82881697d8df5b417b63c2a06c5121d8a9b69410bbf86618','periodic-optics-convergence.zip':'cacd62f5d5213d03dfcd48ab50c2c7c62f53f82013679fb9d0009f4f90dc1cc2'}
for name,digest in expected.items():
    path=raw/name;assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
    with ZipFile(path) as z:assert z.testzip() is None
# From run 46861942764/job 143393218235 retrieved in R7.
old=[(6,'circular',10216,.2065533521,.5992391223),(6,'ellipse',10296,.1202762769,.7148932295),(6,'half',10160,.2859403549,.6341913335),(6,'full',10188,.2964506963,.5940257287),(8,'circular',24472,.2093822435,.5845026191),(8,'ellipse',24004,.1111668893,.7051971618),(8,'half',24144,.2771694722,.6180241415),(8,'full',24136,.2890674904,.577623039)]
results=[]
with ZipFile(raw/'fine-grid-geometry-reference.zip') as z:
 for s in (10,12):
  for shape in ('circular','ellipse','half','full'):
   geom=z.read(f'{shape}-{s}.geom'); data=dict(resolution=s,shape=shape,geometry_sha256=hashlib.sha256(geom).hexdigest(),N=sum(bool(re.fullmatch(r'\s*\d+\s+\d+\s+\d+\s*',x)) for x in geom.decode().splitlines()))
   for pol in ('X','Y'):
    text=z.read(f'out-{shape}-{s}/CrossSec-{pol}').decode(); Q={k:float(v) for k,v in re.findall(r'(?m)^\s*(Qext|Qabs|Qsca)\s*=\s*([\d.Ee+\-]+)',text)};assert len(Q)==3 and min(Q.values())>=0
    Q['closure']=abs(Q['Qext']-Q['Qabs']-Q['Qsca'])/Q['Qext'];data[pol]=Q
   results.append(data)
changes=[]
for shape in ('circular','ellipse','half','full'):
 a,b=(next(r for r in results if r['resolution']==s and r['shape']==shape) for s in (10,12))
 for pol in ('X','Y'):changes.append(abs(a[pol]['Qabs']-b[pol]['Qabs'])/a[pol]['Qabs'])
a=next(r for r in results if r['resolution']==12 and r['shape']=='half');b=next(r for r in results if r['resolution']==12 and r['shape']=='full');sep={p:abs(a[p]['Qabs']-b[p]['Qabs'])/2 for p in ('X','Y')}
# Exact rank-1 example from R7: ||x-b/2||²<=||b||²/4, b=(3/5,4/5).
center=[F(3,10),F(2,5)];x=[F(7,10),F(7,10)];radius2=F(1,4);assert sum((u-v)**2 for u,v in zip(x,center))==radius2
assert min(u*u for u in x)==F(49,100)
# If both coordinates have modulus > 0.7 then triangle inequality makes
# sum of squared distances strictly larger than the radius squared.
# For each coordinate individually max modulus is c_i+r.
assert [(c+F(1,2))**2 for c in center]==[F(16,25),F(81,100)]
# Recover actual DFPT frequencies from files, not an inferred electron-phonon rate.
with ZipFile(raw/'au-reference-outputs.zip') as z:
 ph={}
 for name in ('ph-0_0_0.out','ph-0.5_0_0.out'):
  text=z.read(name).decode(errors='replace'); arr=[float(x) for x in re.findall(r'freq\s*\(\s*\d+\)\s*=\s*([-+\d.]+)\s*\[THz\]',text)];assert len(arr)>=3 and 'JOB DONE' in text;ph[name]=arr[-3:]
out=dict(artifact_sha256=expected,old_adda_rows=old,old_provenance='transcribed R7 GitHub job 143393218235',fine_adda_rows=results,maximum_10_to_12_relative_change=max(changes),maximum_fine_ledger_residual=max(r[p]['closure'] for r in results for p in ('X','Y')),half_vs_full_required_equal_absolute_error_less_than=sep,phonons_THz=ph,sdp_exact_witness=dict(individual=['16/25','81/100'],joint='49/100',x=['7/10','7/10']))
(ROOT/'verification/r7_r8_external_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print('Artifacts verified:',len(expected));print('DDA fine relative change',max(changes),'ledger residual',out['maximum_fine_ledger_residual'],'half/full per-shape abs error must be below',sep);print('DFPT',ph);print('PASS exact R7 witness and recovered archive integrity; no material or continuum closure')
