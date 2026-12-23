"""Independent characteristic solution for the 1D no-diffusion reference model.
The zero-acoustic chemical reference is compared against the FV discretization.
All kinetic inputs are illustrative; spectral grid + analytic variation bound, not interval SCF.
"""
import json, math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.constants import R as Rgas
from math import pi, comb
ROOT=Path(__file__).resolve().parents[1]
d=json.loads((ROOT/'data/design_v13.json').read_text());res=json.loads((ROOT/'results/digital_twin_v13.json').read_text());geo=res['geometry'];op=d['optical'];ch=d['chemistry'];vol=geo['volume_mL']*1e-6;period=geo['residence_s'];duration=d['simulation']['duration_s'];C0=ch['initial_parent_mol_m3'];Eph=geo['photon_J_mol'];Bc=res['coil']['ring_center_B_T_A'];hf=ch['A_proton_T'];capture=ch['branch_capture_assumed'];phi=op['photolysis_probability_assumed'];k=ch['k_over_A_assumed'];h=ch['product_recovery_s_inv_assumed'];z=ch['product_destruction_s_inv_assumed'];K=phi*op['incident_power_W']/(Eph*vol*d['geometry']['illuminated_fraction']);beta=op['absorption_m2_mol_assumed']*op['path_m'];branch=res['transport_reference'][-1]['branch_mean'];branch0=res['spin_scan'][0][2]*capture

def characteristic(n,q,branch):
 x=(np.arange(n)+.5)/n; t=np.full(n,duration,dtype=float); C=np.full(n,C0,dtype=float); P=np.zeros(n);Y=np.zeros(n);loss=np.zeros(n);formed=np.zeros(n);zone=np.searchsorted([.25,.5,1.],x,side='right');remain=(np.array([.25,.5,1.])[zone]-x)*period; nodes,weights=leggauss(q)
 for it in range(int(duration/period)*3+10):
  if np.max(t)<=1e-11:break
  dt=np.minimum(t,remain);m=(zone==0)&(dt>0)
  if m.any():
   tt=dt[m];old=C[m];E=np.expm1(beta*old);Cnew=np.log1p(E*np.exp(-beta*K*tt))/beta;u=.5*tt[:,None]*(nodes[None,:]+1);expo=E[:,None]*np.exp(-beta*K*u);source=K*expo/(1+expo);pn=P[m]*np.exp(-z*tt)+branch*.5*tt*np.sum(weights[None,:]*source*np.exp(-z*(tt[:,None]-u)),axis=1);delta=old-Cnew;loss[m]+=delta-(pn-P[m]);formed[m]+=branch*delta;C[m]=Cnew;P[m]=pn
  m=(zone==2)&(dt>0)
  if m.any():
   removed=P[m]*(-np.expm1(-h*dt[m]));P[m]-=removed;Y[m]+=removed
  t-=dt; remain-=dt; crossed=(remain<1e-10)&(t>1e-11);zone[crossed]=(zone[crossed]+1)%3;remain[crossed]=np.array([.25,.25,.5])[zone[crossed]]*period
 assert max(t)<1e-8
 assert np.max(abs(C+P+Y+loss-C0))<1e-10
 return dict(n=n,quadrature=q,yield_fraction=float(np.mean(Y)/C0),conversion=float(1-np.mean(C)/C0),loss=float(np.mean(loss)/C0),vulnerable=float(np.mean(P)/C0),max_parcel_balance_residual=float(np.max(abs(C+P+Y+loss-C0))/C0),minimum_amount=float(min(C.min(),P.min(),Y.min(),loss.min())),loops=it+1)
rows=[characteristic(n,32,branch) for n in [512,1024,2048,4096]];quad=characteristic(4096,16,branch);baseline=characteristic(4096,32,branch0)
# 9 equivalent protons: exact total-J decomposition. 1001 fields; analytic Lipschitz bound with exact-arithmetic interpretation of samples.
sx=np.array([[0,1],[1,0]],complex)/2;sy=np.array([[0,-1j],[1j,0]],complex)/2;sz=np.diag([.5,-.5]);sing=np.array([0,1,-1,0])/np.sqrt(2);Ps=np.outer(sing,sing);blocks=[]
for j2 in range(1,10,2):
 j=j2/2; n=j2+1; jj=np.arange(-j,j+1); jp=np.zeros((n,n),complex)
 for i,m in enumerate(jj[:-1]):jp[i+1,i]=np.sqrt(j*(j+1)-m*(m+1))
 jm=jp.conj().T;Js=[(jp+jm)/2,(jp-jm)/(2j),np.diag(jj)];m=(9-j2)//2;w=(comb(9,m)-(comb(9,m-1) if m else 0))*n/512;H=sum(np.kron(np.kron(s,np.eye(2)),a) for s,a in zip([sx,sy,sz],Js));Z=np.kron(np.kron(sz,np.eye(2))+np.kron(np.eye(2),sz),np.eye(n));blocks.append((w,n,H,Z,np.kron(Ps,np.eye(n))))
def spin(I):
 v=0.
 for w,n,H,Z,P in blocks:
  E,V=np.linalg.eigh(H+I*Bc/hf*Z);W=abs(V.conj().T@P@V)**2/n;G=(E[:,None]-E[None,:])**2;v+=w*np.sum(W*k*k/(k*k+G))
 return float(v)
Is=np.linspace(0,1.5,1001);s=np.array([spin(I) for I in Is]);lip=Bc/hf/k;maxgrid=float(s.max());gap=lip*(Is[1]-Is[0])/2
# Since S is spectral average of k²/(k²+gap²), |dS/dlog(k)| <= 1/2.
# i0(x) <= exp(x²/4) from the positive series and (m!)² >= m!.
peak=np.sqrt(2)*d['acoustic']['peak_local_rms_pressure_Pa'];x=abs(ch['activation_volume_m3_mol_assumed'])*peak/(Rgas*d['solvent']['T_K']);pressure_gain_bound=x*x/8
best_yield=baseline['yield_fraction'];transfer=best_yield/(capture*maxgrid);yield_gap=transfer*capture*gap+capture*pressure_gain_bound
out=dict(characteristic=rows,quadrature16=quad,zero_field=baseline,reference_FV=res['transport_reference'][-1]['isolated_yield'],reference_characteristic_difference=rows[-1]['yield_fraction']-res['transport_reference'][-1]['isolated_yield'],optimization=dict(fields=len(Is),current_range_A=[0,1.5],grid_best_current_A=float(Is[np.argmax(s)]),grid_best_singlet=maxgrid,lipschitz_per_A=lip,continuous_variation_allowance=gap,acoustic_rate_branch_gain_bound=pressure_gain_bound,conditional_yield_upper_allowance=yield_gap,zero_field_characteristic_yield=best_yield,upper_estimate=best_yield+yield_gap,warning='Analytic interpolation and pressure bounds; sample eigenvalues and characteristic quadrature have no directed rounding enclosure. Only centerline-field, fixed-rate and assumed source model. Not full global plant optimum.'))
(ROOT/'results/transport_audit_v13.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
