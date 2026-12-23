"""Independent sparse floating-point Galerkin cross-check, not an error certificate."""
import numpy as np,json
from itertools import product
from pathlib import Path
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh,expm_multiply
root=Path(__file__).resolve().parents[1];K=2;h=2*K+1

def matrix(n):
 d=3*n;shape=(h,)*d;N=h**d;grid=np.indices(shape).reshape(d,-1).T-K;idx=np.arange(N).reshape(shape);diag=np.sum(grid**2,axis=1)
 if n==2:diag+=np.sum(grid[:,:3]*grid[:,3:],axis=1)
 rows=[np.arange(N)];cols=[np.arange(N)];data=[diag.astype(float)]
 for k in product(range(-1,2),repeat=3):
  if not any(k):continue
  a=np.exp(-25/8*sum(j*j for j in k));shifts=[(k,1)] if n==1 else [(k+tuple(-j for j in k),1),(k+(0,0,0),12),((0,0,0)+k,12)]
  for s,b in shifts:
   fr=tuple(slice(max(0,-i),min(h,h-i)) for i in s);to=tuple(slice(max(0,i),min(h,h+i)) for i in s);c=idx[fr].ravel();r=idx[to].ravel();rows.append(r);cols.append(c);data.append(np.full(c.size,b*a))
 return coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),shape=(N,N)).tocsr()
H=matrix(1);e,v=eigsh(H,k=1,which='SA',v0=np.ones(h**3),tol=1e-12);v=v[:,0].reshape((h,)*3);f=np.zeros((h,)*6)
for k in product(range(-K,K+1),repeat=3):f[tuple(i+K for i in k)+tuple(-i+K for i in k)]=v[tuple(i+K for i in k)]
f=f.ravel();A=matrix(2);y=expm_multiply(-1j*A,f,start=0,stop=.5,num=5,endpoint=True);c=y@f;cert=json.loads((root/'verification/v11/REALTIME_CERT.json').read_text());r=[]
for a,x in zip(cert['records'],c[1:]):r.append({'t':a['t'],'real':float(x.real),'imag':float(x.imag),'abs':float(abs(x)),'inside_magnitude_certificate':bool(a['abs_lower']<=abs(x)<=a['abs_upper'])})
(root/'verification/v11/REALTIME_CROSSCHECK.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2));assert all(x['inside_magnitude_certificate'] for x in r)
