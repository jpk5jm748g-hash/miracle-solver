"""Export R23-C exact effective-control schedules and sampled pulse waveforms."""
import verify_r23_pulse as w
from verify_r23 import ROOT,CAL,N,np
import csv,json
from pathlib import Path
D=ROOT/'device';r=json.loads((ROOT/'results/r23_pulse.json').read_text());spec={'scope':'effective adjacent-ladder RWA model only; no hardware extraction','N':6,'logical_J_g_h':[.6,1.,.4],'T':.4,'delta':.2,'calibration':CAL,'R23_C':{k:r[k] for k in ['durations_us','swap_m','exchange_MHz','chi_MHz','pulse_fits']},'nominal_T1_Tphi_us':[100,150],'stress_T1_Tphi_us':[50,75],'stress_quadrature_and_coupling_factor':1.01,'stress_detuning_MHz_alternating':.02,'readout':'R22 readout concept; no additional calibration','control_module':'independent effective exchange/cross-Kerr targets, not extracted physical coupler'}
(D/'design_r23.json').write_text(json.dumps(spec,indent=2))
for n,defer,label in [(4,False,'physical4'),(20,False,'physical20'),(20,True,'endpoint20')]:
 with (D/f'r23_schedule_{label}.csv').open('w',newline='') as f:
  c=csv.writer(f);c.writerow(['layer','start_us','duration_us','gate','sites','angle_rad','note']);t=0
  for j,(gate,ss,phi) in enumerate(w.v.fusion(n,.2,defer)):
   dt=w.DUR[gate];c.writerow([j,t,dt,gate,';'.join('-'.join(map(str,s)) for s in ss),phi,'16 slices in r23_waveform.csv' if gate=='X' else 'effective square pulse']);t+=dt
with (D/'r23_waveform.csv').open('w',newline='') as f:
 c=csv.writer(f);c.writerow(['delta','slice','start_ns','duration_ns','u_x_rad_per_us','u_y_rad_per_us','u_z_rad_per_us']);
 for d in [.1,.2,.4]:
  phi=-2*d;a,b,z,_=r['pulse_fits'][str(d)]['parameters'];tau=w.DUR['X'];
  for k in range(w.NS):c.writerow([d,k,k*tau*1000/w.NS,tau*1000/w.NS,phi*a*w.env[k]/(2*tau),phi*b*w.der[k]/(2*tau),phi*z*w.esq[k]/tau])
