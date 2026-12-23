"""Exact-time nonnegative Gram-test bounds from published processed Ramsey data.
The y+k*s envelopes are scenarios, not simultaneous statistical intervals.
"""
from fractions import Fraction as F
from pathlib import Path
import zipfile,csv,io,json,hashlib
import numpy as np
from scipy.optimize import minimize
root=Path(__file__).resolve().parents[1];path=root/'data/CAM.116754_PublicDataSummary.zip';z=zipfile.ZipFile(path)
base='PublicDataSummary/Data/Interferometry/';files=sorted(n for n in z.namelist() if n.startswith(base+'CoherenceCurve_') and n.endswith('.txt'))
assert len(files)==38

def raw(n):
 rows=list(csv.DictReader(io.StringIO(z.read(n).decode('utf-8-sig')),delimiter='\t'))
 # Exclude missing times/contrast/error; integer/fraction time values read exactly.
 d={}
 for r in rows:
  try:t,y,e=F(r['t(us)']),F(r['|C|']),F(r['|C|_err'])
  except (ValueError,KeyError,TypeError):continue
  if t>0 and e>=0 and y>=0:
   if t in d: # preserve conservative upper bound in duplicate case
    if y+3*e>d[t][0]+3*d[t][1]:d[t]=(y,e)
   else:d[t]=(y,e)
 return d

def cliques(d):
 # Include time zero; all other times must be observed time differences.
 v=sorted(d);adj={t:{s for s in v if s!=t and abs(s-t) in d} for t in v}
 out=[]
 def bk(R,P,X):
  if not P and not X:out.append((F(0),)+tuple(sorted(R)));return
  u=max(P|X,key=lambda t:len(P&adj[t])) if P|X else None
  for t in sorted(P-(adj[u] if u is not None else set())):
   bk(R|{t},P&adj[t],X&adj[t]);P.remove(t);X.add(t)
 bk(set(),set(v),set());return out

def cert(n,k):
 d=raw(n);cs=cliques(d);best=None
 b={t:min(F(1),y+k*e) for t,(y,e) in d.items()};b[F(0)]=F(1)
 for ts in cs:
  if len(ts)<2:continue
  # nonnegative rational test weights; every acceptance is exact.
  G=[[b[abs(t-s)] for s in ts] for t in ts];N=len(ts);a=np.array([[float(x) for x in r] for r in G]);x0=np.ones(N)/N
  opt=minimize(lambda x:float(x@a@x),x0,jac=lambda x:2*a@x,method='SLSQP',bounds=[(0,1)]*N,constraints=[{'type':'eq','fun':lambda x:x.sum()-1,'jac':lambda x:np.ones(N)}],options={'ftol':1e-11,'maxiter':100})
  ww=[max(0,int(round(10**6*x))) for x in opt.x] if opt.success else [1]*N
  if not sum(ww):ww=[1]*N
  for w in (ww,[1]*N):
   den=sum(w)**2;bound=sum((w[i]*w[j]*G[i][j] for i in range(N) for j in range(N)),F(0))/den
   assert F(0)<bound<=F(1)
   if best is None or bound<best['exact']:
    best={'file':n,'k_sigma_envelope':k,'exact':bound,'times_us':[str(t) for t in ts],'weights_integer':w,'bound':float(bound),'observed_positive_times':len(d),'maximal_cliques':len(cs)}
 if best is None:return None
 best['exact']=str(best['exact']);return best
out=[]
for n in files:
 for k in (0,1,2,3):
  row=cert(n,k)
  if row:out.append(row)
print('curves',len(files),'tests',len(out),flush=True)
for row in out:
 if row['k_sigma_envelope']==3 and any(f'CoherenceCurve_S{i}_' in row['file'] for i in (3,10,11)):
  print(json.dumps(row),flush=True)
result={'source_doi':'10.17863/CAM.116754','source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'method':'nonnegative rational Gram weights at exact measured time differences, magnitude envelopes y+k*reported_error clipped at 1; not a joint confidence statement; assumes normalized characteristic function','results':out}
(root/'verification/v12/PUBLIC_ATOM_TESTS.json').write_text(json.dumps(result,indent=2)+'\n')
with (root/'verification/v12/PUBLIC_ATOM_TESTS.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
