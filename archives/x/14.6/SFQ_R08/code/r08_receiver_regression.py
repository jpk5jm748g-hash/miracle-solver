"""Independent nominal dimensional Kirchhoff-law regression and SPICE deck generator.
The SPICE deck is provided for external GitHub execution; this script does not run SPICE.
"""
from pathlib import Path
import numpy as np, scipy, json, sys
from scipy.integrate import solve_ivp
root=Path(__file__).resolve().parents[1]
a=6.62607015e-34/(4*np.pi*1.602176634e-19);Ic=.0017;Vc=68.97e-6;R=Vc/Ic;C=.5*a*Ic/Vc**2;L=a/(3*Ic);tau=a/Vc;H=20*tau;dur=.48*tau;Itrigger=55*Ic;Ib=.014*Ic;p0=np.arcsin(.014)
bits=[0,1,0,1,1,0,1,0];N=4
# Dimensional state: p phase, V voltage, J link current, Q resistor heat.
def rhs(t,z,drive):
 p=z[:4];V=z[4:8];J=z[8:11];out=np.r_[J,0]-np.r_[0,J]
 inj=np.array([Ib+drive,Ib,Ib,Ib]);return np.r_[V/a,(inj-Ic*np.sin(p)-V/R-out)/C,np.diff(-V)/L,np.sum(V*V/R)]
def run(tol,dist=False):
 z=np.r_[np.full(4,p0),np.zeros(4+3+1)];records=[];all_t=[];all_z=[]
 for bit in bits:
  old=z.copy();t0=len(records)*H
  # Exact piecewise constant forcing, each phase segment sampled separately.
  s1=solve_ivp(lambda t,z:rhs(t,z,Itrigger*bit),(0,dur),z,method='DOP853',rtol=tol,atol=np.r_[np.full(4,tol*.01),np.full(7,tol*1e-5),tol*1e-17],dense_output=True)
  s2=solve_ivp(lambda t,z:rhs(t,z,0),(dur,H),s1.y[:,-1],method='DOP853',rtol=tol,atol=np.r_[np.full(4,tol*.01),np.full(7,tol*1e-5),tol*1e-17],dense_output=True)
  assert s1.success and s2.success;z=s2.y[:,-1]
  ts=np.linspace(0,H,4001);ys=np.column_stack((s1.sol(ts[ts<dur]),s2.sol(ts[ts>=dur]))).T
  rel=ys[:,:4]-old[:4];cross=(rel[:-1,-1]<np.pi)&(rel[1:,-1]>=np.pi);back=(rel[:-1,-1]>=np.pi)&(rel[1:,-1]<np.pi)
  flux=(z[:4]-old[:4])/(2*np.pi)
  energy=lambda s: a*Ic*np.sum(1-np.cos(s[:4]))+.5*C*np.dot(s[4:8],s[4:8])+.5*L*np.dot(s[8:11],s[8:11])
  work=a*(Ib*np.sum(z[:4]-old[:4])+Itrigger*bit*(s1.y[0,-1]-old[0]));heat=z[-1]-old[-1]
  rec={'bit':bit,'flux_ratio':flux.tolist(),'maximum_voltage_V':float(np.max(np.abs(ys[:,4:8]))),'receiver_forward_pi_crossings_grid':int(cross.sum()),'receiver_backward_pi_crossings_grid':int(back.sum()),'receiver_min_max_phase_change_rad':[float(rel[:,-1].min()),float(rel[:,-1].max())],'heat_J':float(heat),'energy_residual_J':float(work-(energy(z)-energy(old))-heat),'link_constraint_max_A':float(np.max(abs(z[8:11]-a*np.diff(-z[:4])/L)))}
  assert max(abs(flux-bit))<1e-5;records.append(rec)
  all_t.extend(t0+ts);all_z.extend(ys)
 return records,np.column_stack([all_t,all_z])
r1,_=run(1e-9);r2,trace=run(1e-12)
res={'scope':'Numerical nominal dimensional ODE; sampled crossing counts are not rigorous crossing certificates; no real quantum noise or manufacturing claim.','bits':bits,'scipy_version':scipy.__version__,'python':sys.version,'rows':r2,'maximum_flux_difference_between_tolerances':float(max(np.max(abs(np.array(x['flux_ratio'])-np.array(y['flux_ratio']))) for x,y in zip(r1,r2))),'maximum_abs_energy_residual_J':max(abs(x['energy_residual_J']) for x in r2)}
(root/'data'/'r08_nominal_regression.json').write_text(json.dumps(res,indent=2)+'\n');np.savetxt(root/'data'/'r08_nominal_trace.csv',trace,delimiter=',',header='t_s,p1,p2,p3,p4,V1,V2,V3,V4,I12,I23,I34,Q_J',comments='')
# Netlist follows the same four-state model; real finite ramp edges are a separate numerical check.
lines=['* R08 4 nonlinear RCSJ JJs with reciprocal inductive loading; deterministic benchmark, not a PDK.',f'.param ALPHA={a:.17g} IC={Ic:.17g} RSH={R:.17g} CJ={C:.17g} LJ={L:.17g} P0={p0:.17g}', '.subckt JJ p n','Bphase 0 phase I=V(p,n)/{ALPHA}','Cphase phase 0 1 IC={P0}','Bsuper p n I={IC}*sin(V(phase))','Rsh p n {RSH}','Cj p n {CJ} IC=0','.ends JJ']
for i in range(1,5):lines.extend([f'Xj{i} n{i} 0 JJ',f'Ib{i} 0 n{i} DC {Ib:.17g}'])
for i in range(1,4):lines.append(f'L{i}{i+1} n{i} n{i+1} {{LJ}} IC=0')
pts=[(0.,0.)];edge=1e-15
for j,bit in enumerate(bits):
 if bit:pts.extend([(j*H,0.),(j*H+edge,Itrigger),(j*H+dur,Itrigger),(j*H+dur+edge,0.)])
pts.append((len(bits)*H,0.));lines+=['Itrig 0 n1 PWL(']+[f'+ {t:.17g} {i:.17g}' for t,i in pts]+['+ )',f'.tran 0.005p {len(bits)*H:.17g} 0 0.005p UIC','.control','set wr_singlescale','set numdgt=17','run','wrdata jtl_r08_receiver.dat v(n1) v(n2) v(n3) v(n4)','quit','.endc','.end']
(root/'code'/'jtl_r08_receiver.cir').write_text('\n'.join(lines)+'\n');print(json.dumps(res,indent=2))
