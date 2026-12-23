"""Independent data, GDS binary record and rational bound checks; no physical sign-off."""
import csv,json,struct,math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'fabrication'
x=json.loads((D/'r10_fabrication.json').read_text());s=json.loads((F/'design.json').read_text())
for fn,N,active,ns in [('THz_epitaxy.csv',263,Q('7124.67'),Q('4.5e10')),('midIR_epitaxy.csv',60,Q('3588'),Q('8e10'))]:
 rows=list(csv.DictReader((F/fn).open()));a=[r for r in rows if int(r['period'])];assert sum(Q(r['thickness_nm']) for r in a)==active;assert set(int(r['period']) for r in a)==set(range(1,N+1));sheet=sum(float(r['thickness_nm'])*1e-7*float(r['Si_nominal_cm3']) for r in a if int(r['period'])==1);assert abs(sheet/float(ns)-1)<1e-12
 for r,t in zip(rows[:-1],rows[1:]):assert Q(r['end_nm'])==Q(t['start_nm'])
# parse GDS from bytes, reconstruct polygons, compare with independent CSV and count geometry
b=(F/'QCL_R10_review.gds').read_bytes();pos=0;cell=None;layer=None;got=[];ends=0
while pos<len(b):
 n,rt,dt=struct.unpack('>HBB',b[pos:pos+4]);assert n>=4 and n%2==0 and pos+n<=len(b);z=b[pos+4:pos+n];pos+=n
 if rt==6:cell=z.rstrip(b'\0').decode('ascii')
 if rt==13:layer=struct.unpack('>h',z)[0]
 if rt==16:
  xy=struct.unpack('>10i',z);assert xy[:2]==xy[-2:];xx=xy[::2];yy=xy[1::2];assert len(set(xx))==2 and len(set(yy))==2;got.append((cell,layer,min(xx),min(yy),max(xx),max(yy)))
 if rt==4:ends+=1
expected=[(r['cell'],int(r['layer']),*[round(float(r[k])*1000) for k in ['x0_um','y0_um','x1_um','y1_um']]) for r in csv.DictReader((F/'mask_rectangles.csv').open())];assert got==expected and ends==1
assert len(set(r[0] for r in got))==6
for r in x['scalar_optical']:
 assert r['dispersion_abs']<2e-10 and 0<r['Gamma']<=1 and 0<r['scalar_fresnel_R']<1 and r['scalar_material_threshold_cm']>r['material_metal_cm']>0
assert len([r for r in x['scalar_optical'] if r['width_um']==9 and r['mode']>0])==0
for r in x['pulse']:
 assert r['peak_sample_K']<=r['steady_K']+1e-7 and abs(r['steady_K']/r['exact_column_steady_upper_K']-1)<2e-8
 assert r['steady_heat_error_Wm2']/(r['Pin_W']/(s['thz' if r['tag']=='THz' else 'midIR']['width_um']*s['thz' if r['tag']=='THz' else 'midIR']['length_um']*1e-12))<1e-8
for r in json.loads((D/'r10_pulse_bound.json').read_text()):
 assert Q(r['peak_bound_exact'])<r['peak_limit_K'] and Q(r['pulse_limit_exact'])>Q('1e-7')
 fine=next(a for a in x['pulse'] if a['tag']==r['tag'] and a['J']==5 and a['on_s']==1e-7 and a['n_active']==128);assert fine['peak_sample_K']+(77 if r['tag']=='THz' else 275)<r['peak_bound_K']
for div in [32,64]:
 r=json.loads((D/f'r10_fullport_{div}.json').read_text());K=np.array([[complex(*a) for a in row] for row in r['K']]);W=(K-K.conj().T)/(2j);a=np.array(r['weighted_drive']);assert r['linearity']<1e-8 and all(a['converged'] for a in r['responses']);assert abs(r['weighted_reconstruction_cm']-r['fac']*np.vdot(a,W@a).real)<1e-9
 old=json.loads((D/f'r9_response_{div}_0.0005_0.002.json').read_text());assert abs(r['weighted_reconstruction_cm']-old['rows']['weighted']['work_gain_cm'])<1e-7
 # rational Sylvester test of -W electrical block on rationalized computed coefficients
 H=-W[1:,1:];a,b,c=map(lambda a:Q(str(float(a))),[H[0,0].real,H[1,1].real,H[0,1].real]);d=Q(str(float(H[0,1].imag)));assert a>0 and a*b-c*c-d*d>0
 bound=r['fac']*(W[0,0]-np.vdot(W[1:,0],np.linalg.solve(W[1:,1:],W[1:,0]))).real;assert abs(bound-r['all_passive_optical_work_upper_cm'])<1e-8 and r['both_floating_gain_cm']<=bound+1e-8
print(f'PASS: two complete epitaxy tables; {len(got)} GDS rectangles in six cells; {len(x["scalar_optical"])} scalar modes; {len(x["receiver"])} receiver screens; {len(x["pulse"])} pulse solves; 2 rational pulse bounds; 10 three-port responses; electrical block sign check of rationalized matrices. NOT a physical fabrication release.')
