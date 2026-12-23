"""Independent field-volume analytic bound and calibrated 36-dim spin response.
Ordinary Python/SciPy; not a native CRY4 simulation or full 8-nucleus sign certificate.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, json, math, time
from scipy.special import eval_gegenbauer
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.constants import mu_0
import r12_design as a
import r6_trajectories as r6
import r5_local as r5
from pathlib import Path
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parent

def ball_certificate():
 # Current-free axisymmetric ball. For each coil pair, Bz axis expansion
 # b_l = sum mu0 a^2/(2 d^3) C_l^(3/2)(z/d)/d^l.
 # Bound grad of zonal solid harmonic of degree n by (n+3)n/2? Explicit
 # |grad(r^n P_n)|/n <= r^(n-1)(1+(n+1)/2), so factor (l+4)/2.
 q=a.sample/.15
 tail=sum(12*(l+4)/2*q**l for l in range(6,200,2))
 # closed tail: sum from j=3, l=2j => (j+2) q^(2j)
 t=q*q; exact_tail=12*t**3*(5/(1-t)+t/(1-t)**2)
 assert abs(tail-exact_tail)<1e-15
 vals=[]
 for R in a.R:
  w=np.array(a.winding(R));rad,z=w.T;d=np.hypot(rad,z);g=rad**2/d**3;assert d.min()>.275 and (d/(d-.15)).max()**3<12
  co=[float(np.dot(g,eval_gegenbauer(l,1.5,z/d)/d**l)/g.sum()) for l in (2,4)]
  term=[abs(v)*a.sample**l*(l+4)/2 for l,v in zip((2,4),co)]
  vals.append(dict(radius_m=R,b2_normalized_m2=co[0],b4_normalized_m4=co[1],analytic_relative_bound=sum(term)+exact_tail,tail=exact_tail))
 bound=np.linalg.norm([v['analytic_relative_bound'] for v in vals]);return dict(axes=vals,all_direction_relative_bound=bound,nT_at_130uT=bound*130e3,scope='analytic continuum bound evaluated in floating arithmetic, excludes leads; coefficient rounding not interval certified')

def driver_ramp(results):
 # anti-windup saturated PI simulation at hot R and L bounds, +0.5 to -0.5 A,
 # rate limit 0.5 A/s, followed by hold; supply rail reduced to ±22 V.
 out=[]
 for d in results['electrical']:
  kp,ki=d['Kp_V_A'],d['Ki_V_As'];rr=d['resistance_hot_plus_shunt_ohm'];rows=[]
  for ll in [.7*d['L_H'],1.3*d['L_H']]:
   def fun(t,z):
    goal=max(-.5,.5-.5*t);er=goal-z[0];raw=kp*er+ki*z[1];v=np.clip(raw,-22,22);integ=er+(v-raw)/kp;return [(v-rr*z[0])/ll,integ]
   tt=np.linspace(0,2.1,2101);v=solve_ivp(fun,(0,2.1),[.5,.5*rr/ki],method='Radau',t_eval=tt,rtol=1e-9,atol=1e-11,max_step=.01);assert v.success
   goal=np.maximum(-.5,.5-.5*tt);raw=kp*(goal-v.y[0])+ki*v.y[1]
   rows.append(dict(L_H=ll,peak_current_A=float(abs(v.y[0]).max()),peak_unsaturated_voltage_V=float(abs(raw).max()),end_current_error_A=float(abs(v.y[0,-1]+.5)),max_tracking_error_A=float(abs(v.y[0]-goal).max())))
  out.append(dict(radius_m=d['radius_m'],cases=rows))
 return out

def spin():
 # Reproduce R7 two-nucleus local-relaxation model. Field in mT, generator rad/us.
 model=r6.build([r6.r3.A[0]],[r6.r3.B[0]],0);Hs=model['H'];P=model['P'].toarray();E=sp.eye(36**2,format='csc',dtype=complex)
 def gen(j):return r6.r3.G*(r5.S[0][j]+r5.S[1][j])-r6.GAM['N']*(r5.N[0][j]+r5.N[1][j])
 ops=[gen(j) for j in range(3)];init=np.r_[r5.vec(P/9),np.zeros(36**2)]
 def run(B):
  dv=np.asarray(B)/1000-np.array([0,0,.05]);dh=sum(v*x for v,x in zip(dv,ops));Ls=[r5.liou(m.toarray()+dh,ks,kt,True) for m,ks,kt in zip(Hs,r6.KS,r6.KT)]
  L=sp.bmat([[Ls[0]-.8*E,.3*E],[.8*E,Ls[1]-.3*E]],format='csc');x=spsolve(-L,init);X=[r5.mat(v) for v in np.split(x,2)];s=sum(k*np.trace(P@v).real for k,v in zip(r6.KS,X));t=sum(k*np.trace((np.eye(36)-P)@v).real for k,v in zip(r6.KT,X));res=float(np.linalg.norm(init+L@x));assert abs(s+t-1)<1e-10 and res<1e-10
  return dict(B_uT=list(B),yield_S=float(s),yield_T=float(t),ledger_error=float(abs(s+t-1)),linear_residual=res)
 cases=[(0,0,50),(50,0,0),(0,50,0),(0,0,-50),(25,0,0),(65,0,0),(0,0,25),(0,0,65),(50.1,0,0),(49.9,0,0),(0,0,50.1),(0,0,49.9)]
 rows=[run(b) for b in cases];d=rows[1]['yield_S']-rows[0]['yield_S'];cert=json.load(open(ROOT/'r7_dual.json'));assert abs(d-cert['contrast'])<1e-10
 return dict(rows=rows,contrast=d,old_certificate_difference=abs(d-cert['contrast']),max_ledger_error=max(v['ledger_error'] for v in rows),max_residual=max(v['linear_residual'] for v in rows),dPhi_dB_x_per_uT=(rows[8]['yield_S']-rows[9]['yield_S'])/.2,dPhi_dB_z_per_uT=(rows[10]['yield_S']-rows[11]['yield_S'])/.2)

def main():
 t=time.time();d=json.load(open(ROOT/'r12_design_results.json'));ball=ball_certificate();print('ball',ball,flush=True);ramp=driver_ramp(d);print('ramp',ramp,flush=True);s=spin();print('spin',s,flush=True)
 # Perturbation bound from R3 applied to reduced model and continuum field + stated additional budget.
 # electron total spin norm for fixed direction =1; two spin-1 nuclei norm <=2.
 kmin=.7;L=(r6.r3.G+2*r6.GAM['N'])/1000/kmin # per uT
 delta=abs(s['contrast']);allowance_uT=delta/(2*L);out=dict(ball=ball,ramp=ramp,spin=s,field_yield_Lipschitz_per_uT=L,maximum_equal_field_error_uT_for_certified_reduced_contrast=allowance_uT,continuum_bound_pair_yield_error=2*L*ball['nT_at_130uT']/1000,runtime_s=time.time()-t)
 (ROOT/'r12_cross_scale.json').write_text(json.dumps(out,indent=2)+'\n');print('result',out,flush=True)
if __name__=='__main__':main()
