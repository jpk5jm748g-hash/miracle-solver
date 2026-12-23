from fractions import Fraction as F
import numpy as np, zipfile, io, json, hashlib, math
from pathlib import Path
Z=zipfile.ZipFile('Glauber_R12_A55_INTEGRATED_1128p_20261219.zip')
def ga(x):
 return F(float(x.real)),F(float(x.imag))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def cj(a):return a[0],-a[1]
def sub(a,b):return add(a,neg(b))
zero=(F(0),F(0));one=(F(1),F(0));ii=(F(0),F(1))
def expectation(V,x):
 # Evaluate sparse quadratic form with exact binary-rational components.
 y=zero
 for j,u in x.items():
  for k,v in x.items():y=add(y,mul(mul(cj(u),ga(V[j,k])),v))
 assert y[1]==0
 return y[0]
def reconstruct(V,j,k):
 p=expectation(V,{j:one,k:one});m=expectation(V,{j:one,k:neg(one)})
 ip=expectation(V,{j:one,k:ii});im=expectation(V,{j:one,k:neg(ii)})
 return (p-m)/4,(ip-im)/4
def get(s):
 n=next(n for n in Z.namelist() if n.endswith(s));b=Z.read(n)
 return np.load(io.BytesIO(b),allow_pickle=False), n,hashlib.sha256(b).hexdigest()
a,path,sha=get('canonical_operator_instance.npz')
rows=[]; direct=0; amp=0; maxrel=0
for aidx in range(1,4):
 V=a[f'O{aidx}_J_per_A'];assert np.array_equal(V,V.conj().T)
 for r in range(1,301):
  v=reconstruct(V,0,r); g=ga(V[r,0]); assert v==g;direct+=1
  v2=mul(cj(v),v)[0]; scale=F(float(a['coupling_J_per_A'][r-1]));err=abs(v2-scale*scale)/(scale*scale)
  maxrel=max(maxrel,float(err));amp+=int(v2==scale*scale)
  rows.append([aidx,r,str(v[0]),str(v[1]),str(v2),float(err)])
b,p2,s2=get('fixture_exact_c168_selected_block_operators.npz')
V=b['H_dev']-b['H_0'];assert np.array_equal(V,b['H_ex'])
f=reconstruct(V,0,1);assert f==ga(b['H_ex'][1,0])
# Independently transfer exact sample values under arbitrary rational Gaussian-unit chart phases.
for phase in (one,neg(one),ii,neg(ii),(F(3,5),F(4,5))):
 assert mul(cj(phase),phase)==one
 assert mul(cj(mul(phase,f)),mul(phase,f))==mul(cj(f),f)
res={'canonical_member':path,'sha256':sha,'exact_reconstructed_edges':direct,'edge_rows':rows,'exact_squared_magnitude_equals_nominal':amp,'max_relative_squared_magnitude_error':maxrel,'fixture_member':p2,'fixture_sha256':s2,'fixture_full_deformation_equals_exchange':True,'fixture_exact_real_J':str(f[0]),'fixture_exact_imag_J':str(f[1]),'fixture_norm_J':math.hypot(float(f[0]),float(f[1])),'gauge_phases_checked':5}
Path('A56/audit/polarization.json').write_text(json.dumps(res,indent=2))
print({k:v for k,v in res.items() if k!='edge_rows'})
