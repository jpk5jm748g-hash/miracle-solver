"""Independent manufacturing corners, calibration noise, finite lead load mismatch and material loss scan.
All finite-mesh results are diagnostics; not statistical guarantees for physical components."""
import r35_external_port_fem as f
import numpy as np, itertools,json
from pathlib import Path
f.SHEAR=.0004
last=json.loads((f.root/'results/r35_fem.json').read_text())['rows'][-1];d=last['design'];a=f.prepare(tuple(last['mesh']));om0=f.om0;muL=f.mu*f.L;mass=d['mass_normalized'];freq=om0*np.sqrt(np.array([1-f.beta,1,1+f.beta]));Z0=om0*d['lead_Z_kg_s']/muL

def calc(D,w,length,rad,m,load=0):
 k=w/f.c;K=f.E*f.Ar*k/np.tan(k*length)/muL;z=(w*f.L/f.cs)**2;C=np.pi*rad**2*f.Ir;phase=w*.1/f.c;Y=C[1]*((1+load)+1j*np.tan(phase))/(1+1j*(1+load)*np.tan(phase));assert Y.real>0
 Q=D+np.diag(K-z*m);p=np.linalg.solve(Q+1j*w*np.diag([C[0],Y])/muL,np.array([2j*w*C[0]/muL,0.]));R=abs(1-p[0])**2;eta=Y.real/C[0]*abs(p[1])**2;A=1-R-eta;assert A>=-1e-7 and eta<1+1e-7
 # Independent Schur energy balance including mismatch at output load.
 assert abs(A-np.vdot(p,D.imag@p).real*muL/(w*C[0]))<2e-7
 return eta,R,max(A,0),float(max(abs(p))),float(.5*C[0]*w*w*f.ain**2*eta)
base=np.array(d['spring_length_m']);rad=np.full(2,d['lead_radius_m']);ms=np.full(2,mass);Ds=[a['resp'](w,f.loss)[0] for w in freq];rows=[]
for w,D in zip(freq,Ds):
 for signs in itertools.product([-1,1],repeat=7):
  signs=np.array(signs);v=calc(D,w,base+1e-6*signs[:2],rad+1e-6*signs[2:4],ms*(1+1e-4*signs[4:6]),.01*signs[6]);rows.append({'f_Hz':w/(2*np.pi),'signs':signs.tolist(),'eta':v[0],'reflection':v[1],'absorption':v[2],'pad_amplitude_ratio':v[3],'power_W':v[4]})
lossrows=[]
for lt in [0,1e-6,1e-5,1e-4,1e-3,1e-2,.05]:
 out=[]
 for w in freq:
  D,_,r=a['resp'](w,lt);v=calc(D,w,base,rad,ms);out.append({'f_Hz':w/(2*np.pi),'eta':v[0],'power_W':v[4],'residual':r,'absorption':v[2]})
 lossrows.append({'loss_tangent':lt,'eta_min':min(x['eta'] for x in out),'cases':out});print('loss',lt,lossrows[-1]['eta_min'],flush=True)
# Noisy center calibration of two parity channels, complex circular bounded perturbations.
# Initial trial K and Z are the preceding mesh parameters, not the finest setting.
prior=json.loads((f.root/'results/r35_fem.json').read_text())['rows'][-2]['design'];Ktest=np.array(prior['ground_k_N_m'])/muL;Ztest=om0*prior['lead_Z_kg_s']/muL;D=Ds[1];Q=D+np.diag(Ktest-f.z0*ms);v=np.array([[1,1],[1,-1]])/np.sqrt(2);dq=np.diag(v.T@Q@v);rr=(dq-1j*Ztest)/(dq+1j*Ztest);h=min(abs(1-rr));delta=1e-4;assert h>delta;bound=2*Ztest*delta/(h*(h-delta));rng=np.random.default_rng(35);cal=[]
for _ in range(2000):
 err=delta*np.sqrt(rng.uniform(size=2))*np.exp(2j*np.pi*rng.uniform(size=2));est=1j*Ztest*(1+rr+err)/(1-rr-err);assert max(abs(est-dq))<=bound*(1+1e-10)
 kk=Ktest-np.mean(est.real);gg=abs((est[0].real-est[1].real)/2);assert min(kk)>0 and gg>0;length=np.arctan(f.E*f.Ar*(om0/f.c)/(kk*muL))/(om0/f.c);rrad=np.full(2,np.sqrt(gg*muL/(om0*f.Ir*np.pi)));vals=[calc(D,w,length,rrad,ms) for w,D in zip(freq,Ds)];cal.append(min(x[0] for x in vals))
report={'scope':__doc__,'corner_samples':len(rows),'corners':rows,'min_corner_eta':min(x['eta'] for x in rows),'min_corner_power_W':min(x['power_W'] for x in rows),'max_corner_pad_amplitude_ratio':max(x['pad_amplitude_ratio'] for x in rows),'loss_scan':lossrows,'calibration':{'seed':35,'samples':len(cal),'complex_error_radius':delta,'inverse_error_bound_normalized':bound,'min_abs_1_minus_r':h,'min_sampled_eta':min(cal),'median_eta':float(np.median(cal)),'max_sampled_eta':max(cal),'scope':'synthetic calibration on computed finite mesh, no hardware measurements'}};(f.root/'results/r35_tolerances.json').write_text(json.dumps(report,indent=2)+'\n');print('corners',report['min_corner_eta'],'calibration',report['calibration'],flush=True)
