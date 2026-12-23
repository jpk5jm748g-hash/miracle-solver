"""Passive linear network target synthesis and driver waveform audit, from R09 reference data."""
import numpy as np, scipy.linalg as la, json,csv,math
from scipy.integrate import quad
from pathlib import Path
P=Path(__file__).resolve().parent
r=json.loads((P/'results_r09.json').read_text()); geo=json.loads((P/'electrostatic_r09.json').read_text());q=r['params'];p=r['best'];D0=q['Doff_GHz'];D1=q['Don_GHz'];f=q['f_GHz'];rr=p['ramp_ns'];hh=p['hold_ns'];A=r['drive']['source_exergy_J']
eps0=8.8541878128e-12;h=6.62607015e-34;e=1.602176634e-19;Phi0=2.067833848e-15;Ec=.25
# Maxwell capacitance target is positive and realizable as an ideal passive capacitor graph.
# Node ordering S,C,B. Capacitance inverse ratios specify harmonic weak coupling at 5 GHz.
Ceff=e*e/(2*h*Ec*1e9)*1e15
Kinv=np.array([[1,.02,.001],[.02,1,.02],[.001,.02,1]])/Ceff
C=np.linalg.inv(Kinv);G=np.array(geo[-1]['C_fF']);add=C-G;assert np.all(add.sum(axis=1)>0)
# list target supplement: positive branch capacitors, plus ground shunts
names=['S','C','B'];comps=[];thick=.2;er=3.9
for i in range(3):
 for j in range(i+1,3):
  cap=-add[i,j];assert cap>0;area=cap*1e-15*(thick*1e-6)/(eps0*er)*1e12;comps.append([names[i]+'-'+names[j],cap,area,math.sqrt(area),'Ideal parallel plate area only; fringe/stack/route unextracted'])
 cap=add.sum(axis=1)[i];area=cap*1e-15*(thick*1e-6)/(eps0*er)*1e12;comps.append([names[i]+'-GND',cap,area,math.sqrt(area),'Ideal parallel plate area only; fringe/stack/route unextracted'])
with open(P/'BOM_r09.csv','w') as o:
 w=csv.writer(o);w.writerow(['component','supplement_fF','ideal_overlap_um2','ideal_square_side_um','qualification']);w.writerows(comps)
# Exact passive generalized eigenvalue synthesis, no RWA needed for linear poles.
# Using frequency in GHz and capacitance in fF; stiffness units fF*GHz^2.
Ca=C[0,0]-C[0,2];Cs=C[0,0]+C[0,2];Cb=C[1,1];m=-C[0,1];fa=4.9975
kq=fa**2*Ca
# Symmetric/bus determinant at desired eigenvalue x: (kq-x*Cs)(kb-x*Cb)-2*x*x*m*m=0
# Off and on exact pole target
poles=[]
for label,target in [('off',fa),('on',fa-.01)]:
 x=target**2;kb=x*Cb+2*x*x*m*m/(kq-x*Cs)
 st=np.diag([kq,kb,kq]);ev=np.sqrt(la.eigh(st,C,eigvals_only=True));L=1e6/((2*np.pi)**2*np.array([kq,kb,kq])) # correction: 1/(fF GHz^2) =1e-3 H=1e6 nH
 assert min(ev)>0 and np.min(abs(ev-target))<1e-10
 assert abs(ev[1]-ev[0]-(0 if label=='off' else .01))<1e-10
 poles.append(dict(label=label,frequencies_GHz=ev.tolist(),L_nH=L.tolist(),stiffness=st.diagonal().tolist()))
# Flux waveform exactly matched to specified bus-frequency half-cosine ramp in harmonic transmon approximation.
Ejmax=(f+D0+Ec)**2/(8*Ec);M=r['drive']['M_H'];L=r['drive']['L_H']
def cur(t):
 D=D0+(D1-D0)*.5*(1-np.cos(np.pi*t/rr));rat=(f+D+Ec)**2/(8*Ec*Ejmax);return Phi0/(np.pi*M)*np.arccos(np.clip(rat,-1,1))
Ip=cur(rr);I2=(2*quad(lambda x:cur(x)**2,0,rr,epsabs=1e-18)[0]+hh*Ip*Ip)*1e-9;Ereact=L*Ip*Ip/2;eta=r['base']['eta_B']
# Resource comparison: positive source exergy + unrecovered electrical drive. No cryostat/controller/restore costs included.
recovery=[dict(R_ohm=R,loss_J=R*I2,eta_upper_model=eta*A/(A+R*I2)) for R in [0,1e-12,1e-10,1e-8,1e-6,1e-3,50]]
# Ideal pure two-level donor loading: repeated exact exchange does not generate exergy. Off-coupling limits target.
ret=r['retention_limits'];Jmax=[x for x in ret if x['hold_ns']==1000 and x['loss_budget']==.001][0]['g_off_max_Hz']
# Degenerate perturbation: at exact off, sym/bus eigenmode slope p_bus. Approx frequency slope, not a continuous tolerance proof.
_,vv=la.eigh(np.array([[.0025,np.sqrt(2)*.05],[np.sqrt(2)*.05,D0]]));slope=vv[1,0]**2;max_bus_error=2*Jmax/slope
# Exact inverse of the symmetric eigenvalue branch in the single-excitation model.
# Inverting lambda=d-... gives D=lambda+2*c^2/(d-lambda).
d=.0025;c=.05;z=2*Jmax*1e-9
off_interval=[lam+2*c*c/(d-lam) for lam in [-d-z,-d+z]]
out=dict(Ceff_fF=Ceff,C_target_fF=C.tolist(),C_geometry_fF=G.tolist(),supplements_fF=add.tolist(),ground_supplement_fF=add.sum(axis=1).tolist(),poles=poles,flux_audit=dict(I_peak_A=Ip,int_I2_A2s=I2,peak_reactive_J=Ereact,R_1pct_ohm=.01*A/I2,unrecovered_fraction_1pct=.01*A/Ereact,loss_R50_J=50*I2,recovery=recovery),off_slope_bus_participation=slope,first_order_bus_frequency_tolerance_Hz=max_bus_error,exact_single_excitation_off_interval_GHz=off_interval,scope='Passive ideal target synthesis only; 3D extraction excludes MIM capacitors, junctions, routes, readout and package. Harmonic network not the hard-core spin model.')
(P/'synthesis_r09.json').write_text(json.dumps(out,indent=2,default=float)+'\n');print(json.dumps(out,indent=2,default=float))
