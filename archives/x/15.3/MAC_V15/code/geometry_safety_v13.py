"""Internal finite-difference curved Stokes cross-section and analytic current-trip audit.
No hardware timing, material or finite-Reynolds validation is implied.
"""
from pathlib import Path
from itertools import product
import json, numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
ROOT=Path(__file__).resolve().parents[1];d=json.loads((ROOT/'data/design_v13.json').read_text());r=json.loads((ROOT/'results/digital_twin_v13.json').read_text());a=d['geometry']['lumen_radius_m'];R=d['geometry']['major_radius_m'];Q=d['geometry']['flow_m3_s'];mu=json.loads((ROOT/'results/github_eos_v9.json').read_text())['records'][-1]['properties']['V'];length=r['geometry']['length_m']
def stokes(n,Rratio):
 x=np.linspace(-1,1,n); h=x[1]-x[0]; X,Z=np.meshgrid(x,x,indexing='ij');mask=X*X+Z*Z<1-1e-12; ids=-np.ones((n,n),int);ids[mask]=np.arange(mask.sum());rows=[];cols=[];vals=[];rhs=[]
 for i,j in np.argwhere(mask):
  p=ids[i,j];xx,zz=X[i,j],Z[i,j];rc=Rratio+xx;diag=1/rc**2
  for axis,(left,right) in enumerate([(np.sqrt(max(0,1-zz*zz))+xx,np.sqrt(max(0,1-zz*zz))-xx),(np.sqrt(max(0,1-xx*xx))+zz,np.sqrt(max(0,1-xx*xx))-zz)]):
   hm=min(h,left);hp=min(h,right);dm=2/(hm*(hm+hp));dp=2/(hp*(hm+hp));f=1/rc if axis==0 else 0.; # derivative term in -L
   diag+=2/(hm*hp)-f*(hp-hm)/(hm*hp)
   cm=-dm+f*hp/(hm*(hm+hp));cp=-dp-f*hm/(hp*(hm+hp));
   for sign,coef in [(-1,cm),(1,cp)]:
    ii=i+sign if axis==0 else i;jj=j+sign if axis==1 else j
    if 0<=ii<n and 0<=jj<n and mask[ii,jj]:rows.append(p);cols.append(ids[ii,jj]);vals.append(coef)
  rows.append(p);cols.append(p);vals.append(diag);rhs.append(Rratio/rc)
 A=coo_matrix((vals,(rows,cols)),shape=(len(rhs),len(rhs))).tocsr();b=np.array(rhs);u=spsolve(A,b);v=np.zeros_like(X);v[mask]=u;integral=float(u.sum()*h*h);grad=Q*mu/(a**4*integral);delta=grad*length;scale=grad*a*a/mu;res=float(max(abs(A@u-b)));assert u.min()>0
 return dict(n=n,unknowns=int(mask.sum()),residual=res,dimensionless_flux=integral,deltaP_Pa=delta,max_velocity_m_s=float(v.max()*scale),max_profile_difference_vs_straight=float(np.max(abs(v-np.maximum(0,1-X*X-Z*Z)/4))),x=x,v=v*scale)
rows=[]
for n in [33,65,129,257]:
 row=stokes(n,R/a);rows.append({k:v for k,v in row.items() if k not in ['x','v']});print('CURVED',rows[-1],flush=True)
np.savez_compressed(ROOT/'results/curved_flow_v13.npz',x_normalized=row['x'],axial_velocity_m_s=row['v']);straight=stokes(129,1e9);straight={k:v for k,v in straight.items() if k not in ['x','v']}
# Independent inhibit contract: sensor reading threshold 1.90 A, error <=0.02 A; worst L>=7mH; 12V max.
# For I>=0 and R>=0, I_dot<=Vmax/Lmin. This is an assumption-bounded model proof.
threshold=1.9;error=.02;Lmin=.007;Vmax=12.;Icap=2.;tau0=d['simulation']['electrical_dt_s'];tau=.00004;latency_max=(Icap-threshold-error)*Lmin/Vmax
bound=lambda t:threshold+error+Vmax*t/Lmin
# ZOH exact response at chosen assumed box corners and at zero resistance (global derivative limit).
peak=[]
for initial,L,V,Rval,delay in product([threshold-error,threshold+error],[Lmin,.009],[0.,Vmax],[0.,1.8,2.6],[0.,tau]):
 current=initial+V*delay/L if Rval==0 else V/Rval+(initial-V/Rval)*np.exp(-Rval*delay/L);peak.append(max(initial,current))
assert max(peak)<=bound(tau)+1e-14 and bound(tau)<Icap
out=dict(curved_stokes=rows,straight_limit=straight,notes='Stokes only, unidirectional axisymmetric toroidal solution. Inertial secondary flow, finite Dean number, fittings, pump and flow-dependent wall mechanics excluded. Grid differences are not certified bounds.',trip_contract=dict(threshold_A=threshold,sensor_error_A=error,assumed_min_L_H=Lmin,bus_bound_V=Vmax,maximum_latency_s=latency_max,selected_latency_s=tau,peak_bound_A=bound(tau),original_sample_only_bound_A=bound(tau0),corner_cases=len(peak),max_corner_A=max(peak),warning='A timing/inductance contract, not measured circuit response or safety certification; power stage and independent protection must be physically qualified.'))
(ROOT/'results/geometry_safety_v13.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2),flush=True)
