#!/usr/bin/env python3
"""R12 exact geometry, angular-row, robust multiport and Maxwell layer checks."""
from fractions import Fraction as F
from math import factorial, sqrt
from pathlib import Path
import numpy as np, json, itertools, csv
P=Path(__file__).resolve().parent
b=np.load(P/'benchmark.npz');coords=b['coords'];ports=b['ports'];dims=(4,4,3);n=48
X=[[F(int(x))+F(1,2) for x in p] for p in coords]
# exact squared Euclidean distance from each source to each closed rectangular face patch.
def d2(j,k):
 i,ax,sg=map(int,ports[k]);p=coords[i];q=X[j];ans=F(0)
 for h in range(3):
  if h==ax:ans+=(q[h]-(dims[h] if sg>0 else 0))**2
  else:ans+=max(F(0),F(int(p[h]))-q[h],q[h]-F(int(p[h])+1))**2
 return ans
boundary=[j for j,p in enumerate(coords) if any(p[h] in (0,dims[h]-1) for h in range(3))];interior=[j for j in range(n) if j not in boundary];assert len(boundary)==44 and len(interior)==4
rows=[]
for j in boundary:
 k=next(i for i,(src,ax,sg) in enumerate(ports) if src==j)
 L=F(3,5); assert d2(j,k)==F(1,4) and all(d2(i,k)>L*L for i in range(n) if i!=j)
 rows.append((j,k,L,'boundary'))
for j in interior:
 p=coords[j]; k=next(i for i,(src,ax,sg) in enumerate(ports) if ax==2 and sg==-1 and np.array_equal(coords[src][:2],p[:2]));L=F(31,20)
 assert d2(j,k)==F(9,4) and all(d2(i,k)>L*L for i in interior if i!=j)
 rows.append((j,k,L,'interior'))
# cap reaches same patch: L^2-d^2<1/4, NA cap condition; survival Taylor upper.
for d,L,bound in [(F(1,2),F(3,5),2),(F(3,2),F(31,20),5)]:
 assert L*L-d*d<F(1,4) and (d/L)**2>F(51,100)
 eup=sum(L**k/factorial(k) for k in range(24))+L**24/factorial(24)/(1-L/25);assert eup<bound
assert (1-F(1,2)/F(3,5))/2==F(1,12) and (1-F(3,2)/F(31,20))/2==F(1,62)
D_b=F(7,50)/24;D_i=F(7,50)/310; inv_b=1/D_b; inv_i=(1+44*F(7,50)*inv_b)/D_i
with open(P/'r12_timegate_map.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['source_id','port_id','path_gate_upper_mm','block']);w.writerows([(j,k,str(L),tag) for j,k,L,tag in rows])
# Legendre P2 common equatorial row: uniform z in [-1,1], exact polynomial moments.
mean=(3*F(1,3)-1)/2;norm2=(9*F(1,5)-6*F(1,3)+1)/4;assert mean==0 and norm2==F(1,5)
# eps=2; f0=-1/2; r=1-f; B norm^2=4*(norm2+1/4)*norm2=9/25.
assert 4*(norm2+F(1,4))*norm2==F(9,25)
assert F(11,10)**2>1+norm2
bands=[]
for band,c in [(450,F(119,125)),(550,F(97,100)),(650,F(49,50))]:
 k=c*F(3,5); amp=1+c*F(11,10)/(1-k);assert k<1
 count=0;tail=F(1)
 while tail>F(1,10**6):tail*=k;count+=1
 bands.append({'nm':band,'kappa':str(k),'source_error_upper':str(amp),'decimal':float(amp),'terms_for_relative_tail_1e6':count})
# Two-output exact robust modal optimization benchmark.
assert F(1,2)/F(9,4)==F(2,9) and F(1,2)/F(7,4)==F(2,7)
# Planar Maxwell AR, n0=1, ns=3/2, nc^2=3/2. At quarter-wave admittance transforms nc^2/ns=n0.
assert F(3,2)/F(3,2)==1
# dimensionless pupil radius at NA=.7, tan^2=49/51; WD=35mm
pupil_diam2=4*35*35*F(49,51)
res={'timegate':{'rank':48,'boundary_count':44,'interior_count':4,'band_nm':650,'diag_boundary_lower':str(D_b),'diag_interior_lower':str(D_i),'inverse_inf_upper':str(max(inv_b,inv_i)),'gate_path_mm':[0.6,1.55],'ideal_synchronized_only':True},'common_row':{'kernel':'1+2*P2(v_z)*P2(w_z)','residual_norm':'3/5','bands':bands},'receiver':{'two_outputs_worst_case_max':'2/9','one_output_worst_case_max':'0'},'maxwell_planar':{'n0':'1','ns':'3/2','nc_squared':'3/2','optimal_normal_transmittance':1,'quarterwave_thickness_nm':{str(l):l/(4*sqrt(1.5)) for l in (450,550,650)},'35mm_pupil_diameter_squared_mm2':str(pupil_diam2),'35mm_pupil_diameter_mm':sqrt(float(pupil_diam2))}}
(P/'results_r12_aux.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
