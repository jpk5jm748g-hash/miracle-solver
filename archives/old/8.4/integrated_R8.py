"""End-to-end model cross-check using calibrated optical network and full heater-bank residuals.
External sources, detectors, polarization conversion and physical heater characterization excluded.
"""
import json,csv,numpy as np
from pathlib import Path
from numpy.polynomial.hermite import hermgauss
from network_R8 import solve,N,M,n,links,nsite,nlink,p as base,fsr
p=Path(__file__).parent;s=json.loads((p/'simulation_R8.json').read_text());K=s['network']['optimized_bus_power'];f0=s['network']['center_offset_GHz'];eta=s['network']['eta']
r=list(csv.DictReader((p/'control_settings_R8.csv').open())); vals={row['target']:row for row in r}
# Heater at top site straight is split across its two adjacent segments. Both link arcs are independent.
def phases(rail,key):
 e=np.zeros(n)
 for y in range(M):
  for x in range(N):
   i=4*(y*N+x);v=float(vals[f'R{rail}_S{x}_{y}_H'][key]);e[i:i+2]=v/2
 for j,(_,_,_,x,y,typ) in enumerate(links):
  q=4*nsite+2*j;e[q]=float(vals[f'R{rail}_{typ}{x}_{y}_A'][key]);e[q+1]=float(vals[f'R{rail}_{typ}{x}_{y}_B'][key])
 return e
xs,ws=hermgauss(41);ws/=np.sqrt(np.pi);offs=np.sqrt(2)*.10*xs; rng=np.random.default_rng(314159);ce=[rng.normal(0,.03,2*nlink) for i in range(2)]
results=[]
for state,key in [('untrimmed','initial_phase_error_rad'),('trimmed','residual_phase_error_rad')]:
 rails=[]
 for j in range(2):
  pe=phases(j,key);rails.append(np.array([solve(f0+f,2.,K,coupler_error=ce[j],segment_phase_error=pe)[0][1,0] for f in offs]))
 a,b=rails;A=float(ws@abs(a)**2);B=float(ws@abs(b)**2);C=complex(ws@(a*b.conj()));q=A+B-2*C.real;x=np.clip((B-C.real)/q,0,1) if q>1e-14 else 0.;F=float(x*x*A+(1-x)**2*B+2*x*(1-x)*C.real)
 results.append(dict(state=state,rail_0_power=A,rail_1_power=B,worst_survival=min(A,B),worst_reference_fidelity=F,spectral_coherence=float(abs(C)/np.sqrt(A*B)),phase_of_coherence_rad=float(np.angle(C)),fixed_phase_10_qubit_product_fidelity=F**10))
# Extended bandwidth grid. It is sampled, not rigorous interval certification.
freq=np.linspace(f0-30,f0+30,2401);arr=np.array([abs(solve(f,2.,K)[0][1,0])**2 for f in freq]);i=1200;left=right=i
while left>0 and arr[left-1]>=eta/2:left-=1
while right<len(arr)-1 and arr[right+1]>=eta/2:right+=1
band=dict(sampled_start_GHz=float(freq[left]),sampled_stop_GHz=float(freq[right]),sampled_width_GHz=float(freq[right]-freq[left]),censored=left==0 or right==len(arr)-1,step_GHz=.025,threshold=eta/2)
with (p/'extended_spectrum_R8.csv').open('w') as f:w=csv.writer(f);w.writerow(['offset_GHz','cross_power']);w.writerows(zip(freq,arr))
summary=dict(scope='one simulated closed-loop calibration example, not a measured hardware result; coupling error sampled independently; residuals from hypothetical thermal model',reference_sigma_GHz=.1,quadrature_nodes=41,results=results,extended_sample_bandwidth=band)
(p/'integrated_R8.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
