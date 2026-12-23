"""Exact rational upper bounds on spectral WINDOW mass, using both published
Ramsey phase and amplitude, not merely |C|. Error envelopes are scenarios.
Source Etrych et al., PRX 15 021070 (2025), doi:10.17863/CAM.116754.
No statistical joint coverage or calibration is asserted.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from math import factorial
import csv,io,json,zipfile,hashlib
root=Path(__file__).resolve().parents[1]
path=root/'data/CAM.116754_PublicDataSummary.zip'
# Machin pi enclosure, alternating arctangent series, exact rational arithmetic.
def atan_interval(q,n=24):
 s=sum((F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n)),F(0))
 t=F((-1)**n,(2*n+1)*q**(2*n+1));return min(s,s+t),max(s,s+t)
a,b=atan_interval(5);c,d=atan_interval(239)
pi_lo,pi_hi=16*a-4*d,16*b-4*c
p0=F(3141592653589793,10**15);p1=p0+F(1,10**15)
assert p0<=pi_lo<=pi_hi<=p1
PI=p1
# Round angle in units of pi to 1e-10, keep rounding and pi approximation error.
@lru_cache(maxsize=100000)
def cos_upper(theta):
 theta=(theta+1)%2-1
 q=theta*10**10; z=F(q.numerator//q.denominator,10**10)
 x=p0*z
 # degree 24, next Taylor error bounded by |x|^26/26! (Taylor degree 25)
 xx=x*x; term=F(1);s=term
 for j in range(1,13):
  term=-term*xx/((2*j-1)*(2*j));s+=term
 err=abs(x)**26/factorial(26)+PI/10**10+F(1,10**15)
 up=s+err
 # Outward rounding to keep subsequent rational sums efficient.
 n=up*10**12;return min(F(1),F(-((-n.numerator)//n.denominator),10**12))

def data(z,n):
 out={}
 for r in csv.DictReader(io.StringIO(z.read(n).decode('utf-8-sig')),delimiter='\t'):
  try:t,A,sA,phase,sP=map(F,(r['t(us)'],r['|C|'],r['|C|_err'],r['phi_c/pi'],r['phi_c/pi_err']))
  except (ValueError,KeyError,TypeError):continue
  if t>0 and min(A,sA,sP)>=0:
   # Any duplicate: retain first; its scenario is itself a constraint.
   out.setdefault(t,(A,sA,phase,sP))
 return out

def exact_re(d,t,f,k):
 if t==0:return F(1)
 A,sA,phase,sP=d[abs(t)]
 theta=phase+2*f*abs(t)/1000 # C(t)=int exp(-i 2 pi f' t/1000) dnu
 # |A exp(i phi)-A0 exp(i phi0)| <= |A-A0| + A0 |phi-phi0|
 return min(F(1),A*cos_upper(theta)+k*sA+A*k*PI*sP)

def cert(d,ts,ww,f,delta,k):
 den=sum(ww);w=[F(a,den) for a in ww]
 mean=sum((v*t for v,t in zip(w,ts)),F(0))
 var=sum((v*(t-mean)**2 for v,t in zip(w,ts)),F(0))
 lb=1-2*(PI*delta/1000)**2*var
 if lb<=0:return None
 n=sum((w[i]*w[j]*exact_re(d,ts[i]-ts[j],f,k) for i in range(len(ts)) for j in range(len(ts))),F(0))
 if n<0:return {'inconsistent':True,'upper':str(n),'times_us':list(map(str,ts)),'weights':ww}
 return {'bound':min(F(1),n/lb**2),'times_us':list(map(str,ts)),'weights':ww,'numerator':str(n),'kernel_lower':str(lb**2)}

z=zipfile.ZipFile(path); base='PublicDataSummary/Data/Interferometry/'
files=sorted(n for n in z.namelist() if n.startswith(base+'CoherenceCurve_') and n.endswith('.txt'));assert len(files)==38
old=json.loads((root/'verification/v12/PUBLIC_ATOM_TESTS.json').read_text())['results']; old={r['file']:r for r in old if r['k_sigma_envelope']==3}
results=[];inconsistent=[]
for name in files:
 d=data(z,name)
 if not d:continue
 candidates=[((F(0),t),[1,1]) for t in d]
 if name in old:
  ts=tuple(map(F,old[name]['times_us']));ww=old[name]['weights_integer']
  if all(abs(t-s)==0 or abs(t-s) in d for t in ts for s in ts):candidates.append((ts,ww))
 for f in map(F,[-100,-50,-25,0,25,50,100]):
  best=None
  for ts,ww in candidates:
   r=cert(d,ts,ww,f,F(2),3)
   if r is None:continue
   if r.get('inconsistent'):
    inconsistent.append({'file':name,'center_kHz':str(f),**r});continue
   if best is None or r['bound']<best['bound']:best=r
  if best:
   bd=best['bound'];best['exact_bound']=str(bd);n=bd*10**6;best['upper_outward']= -((-n.numerator)//n.denominator)/10**6;del best['bound']
   results.append({'file':name,'center_kHz':int(f),'halfwidth_kHz':2,'k_error':3,**best})
out={'source_doi':'10.17863/CAM.116754','source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'curves':len(files),'windows':len(results),'inconsistent_witnesses':inconsistent,'results':results}
(root/'verification/v13/COMPLEX_WINDOWS.json').write_text(json.dumps(out,indent=2)+'\n')
with (root/'verification/v13/COMPLEX_WINDOWS.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
print('curves',len(files),'windows',len(results),'inconsistent',len(inconsistent))
for r in results:
 if any(f'CoherenceCurve_S{i}_' in r['file'] for i in (3,10,11)) and r['center_kHz'] in [-25,0,25]:print(r['file'].split('/')[-1],r['center_kHz'],r['upper_outward'],r['times_us'])
