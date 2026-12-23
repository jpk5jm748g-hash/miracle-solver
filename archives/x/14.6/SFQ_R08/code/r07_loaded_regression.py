"""Independent deterministic ODE regression and SPICE input generation.
Explicit inductive branch currents, matched load and physical current balance;
not an external simulator or a stochastic/roundoff certificate.
"""
from pathlib import Path
import json, math, numpy as np
from scipy.integrate import solve_ivp
root=Path(__file__).resolve().parents[1];a=6.62607015e-34/(4*math.pi*1.602176634e-19);ic=.0017;vc=.00008;R=vc/ic;C=.5*a*ic/vc**2;L=a/(1.84*ic);tau=a/vc
Rl=4*R;Ri=4*R/3;Cl=C/5;Ci=4*C/5;p0=math.asin(.014);period=20.;duration=.48;edge=1e-15/tau;bits=[0,1,0,1,1,0,1,0];phi0=2*math.pi*a
# State [phase(3), voltage/Vc(3), link current/Ic(2), cumulative normalized load/shunt heat(2)]
# use C and conductances separately instead of phase-Laplacian substitution.
G=np.array([1/R,1/R,1/Ri+1/Rl]);Ct=np.array([C,C,Ci+Cl]);links=np.array([[1.,0.],[-1.,1.],[0.,-1.]])
def f(t,y,drive):
 p,v,l=y[:3],y[3:6],y[6:8];I=np.array([.014+drive,.014,.014]);vp=vc*v
 dv=(ic*(I-np.sin(p)-links@l)-G*vp)*tau/(Ct*vc);dl=(links.T@vp)*tau/(L*ic)
 return np.r_[v,dv,dl,v[2]**2*R/Rl,np.sum(v*v)]
results=[]
for tol in (1e-9,1e-12):
 y=np.r_[np.full(3,p0),np.zeros(7)];counts=[];heats=[];load=[];max_link=0
 for b in bits:
  old=y.copy()
  for t0,t1,fun in [(0,edge,lambda t:38.22*b*t/edge),(edge,duration,lambda t:38.22*b),(duration,duration+edge,lambda t:38.22*b*(1-(t-duration)/edge)),(duration+edge,period,lambda t:0.)]:
   sol=solve_ivp(lambda t,z:f(t,z,fun(t)),(t0,t1),y,method='DOP853',atol=tol*.01,rtol=tol,max_step=.1)
   assert sol.success; y=sol.y[:,-1];max_link=max(max_link,float(np.max(abs(sol.y[6:8]-1.84*links.T@sol.y[:3]))))
  counts.append(((y[:3]-old[:3])/(2*math.pi)).tolist());heats.append(float((y[-1]-old[-1])*a*ic));load.append(float((y[-2]-old[-2])*a*ic))
 assert np.max(abs(np.array(counts)-np.array(bits)[:,None]))<1e-5
 results.append({'rtol':tol,'integrated_flux_quanta':counts,'shunt_heat_J':heats,'load_heat_J':load,'link_constraint_max':max_link})
# Explicit load with independent ideal integrator outside simulated network.
points=[(0,0.)]
for j,bit in enumerate(bits):
 t=j*period*tau
 if bit:points.extend([(t,0),(t+1e-15,38.22*ic),(t+duration*tau,38.22*ic),(t+duration*tau+1e-15,0)])
points.append((len(bits)*period*tau,0));pwl=' '.join(f'{t:.17g} {u:.17g}' for t,u in points)
deck=f'''* R07 matched passive output termination. Nominal finite-edge regression only.
.param ALPHA={a:.17g} IC={ic:.17g} RSH={R:.17g} CJ={C:.17g} LJ={L:.17g} P0={p0:.17g}
.subckt JJ p n params: RS={{RSH}} CS={{CJ}}
Bphase 0 phase I=V(p,n)/{{ALPHA}}
Cphase phase 0 1 IC={{P0}}
Bsuper p n I={{IC}}*sin(V(phase))
Rsh p n {{RS}}
Cj p n {{CS}} IC=0
.ends JJ
Xj1 a 0 JJ
Xj2 b 0 JJ
Xj3 c 0 JJ RS={Ri:.17g} CS={Ci:.17g}
Rload c 0 {Rl:.17g}
Cload c 0 {Cl:.17g} IC=0
L12 a b {{LJ}} IC=0
L23 b c {{LJ}} IC=0
Ib1 0 a DC {ic*.014:.17g}
Ib2 0 b DC {ic*.014:.17g}
Ib3 0 c DC {ic*.014:.17g}
Itrig 0 a PWL({pwl})
.tran 0.005p {len(bits)*period*tau:.17g} 0 0.005p UIC
.control
set wr_singlescale
set numdgt=17
run
wrdata jtl_r07_loaded.dat v(a) v(b) v(c)
quit
.endc
.end
'''
(root/'code/jtl_r07_loaded.cir').write_text(deck)
out={'scope':'independent direct-current-balance DOP853 numerical regression only; finite edge differs from ideal certificate; SPICE deck written, not run','bits':bits,'period_s':period*tau,'results':results,'max_flux_difference_between_tolerances':float(np.max(abs(np.array(results[0]['integrated_flux_quanta'])-np.array(results[1]['integrated_flux_quanta']))))}
(root/'data/r07_loaded_regression.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));print('PASS: loaded nominal ODE regression')
