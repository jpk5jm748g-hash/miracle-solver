"""Export selected R24 effective frame schedule, never a fabrication netlist."""
import verify_r24_device as v
from verify_r24_device import w,np,ROOT,N,J,g,h,T,CAL
import csv,json
cfg=v.configure(2,True,xwidth=.010,zzwidth=.006);seq=w.v.fusion(1,.2,False);t=0.;rows=[];phase=0.;i=0;layer=0
while i<len(seq):
 gate,ss,phi=seq[i];layer+=1
 if gate=='ZZ':
  assert seq[i+1][0]=='ZZ' and seq[i+1][2]==phi;ss=ss+seq[i+1][1];i+=2;gate='ALL_ZZ';tau=.006
 elif gate=='Z':
  phase+=phi;i+=1;tau=0.
 else:tau=w.DUR[gate];i+=1
 for s in ss:rows.append(dict(layer=layer,start_ns=t*1000,width_ns=tau*1000,gate=gate,sites=':'.join(map(str,s)),angle_rad=phi,common_logical_frame_phase_rad=phase))
 t+=tau
with (ROOT/'device/r24_schedule_one_period.csv').open('w',newline='') as f:
 dw=csv.DictWriter(f,fieldnames=rows[0].keys());dw.writeheader();dw.writerows(rows)
# IQ controls in the logical frame; hardware phase accumulator must implement all virtual-Z updates.
phi=-2*g*.2;p,e=w.fit(phi);tau=w.DUR['X'];rows=[]
for i in range(w.NS):
 rows.append(dict(slice=i,start_ns=tau*1000*i/w.NS,width_ns=tau*1000/w.NS,I_rad_per_us=phi/(2*tau)*p[0]*w.env[i],Q_rad_per_us=phi/(2*tau)*p[1]*w.der[i],Z_rad_per_us=phi/tau*p[2]*w.esq[i]))
with (ROOT/'device/r24_IQ_frame_waveform.csv').open('w',newline='') as f:
 dw=csv.DictWriter(f,fieldnames=rows[0].keys());dw.writeheader();dw.writerows(rows)
cfg.update(dict(scope='effective RWA ports only; not extracted device',N=N,J=J,g=g,h=h,delta=.2,logical_period=T,physical_period_ns=t*1000,calibration=CAL,ring_edges=[[i,(i+1)%N] for i in range(N)],antipodal_edges=[[i,i+3] for i in range(3)],IQ_fit_parameters=p.tolist(),IQ_fit_error=e,virtual_frame_note='logical phase convention; phase-correct following pulses and readout',acceptance='all-zero input, 20 periods; overlap >=.9; sampled layer-end leakage <=.01; energy error <=.1',nominal_T1_Tphi_us=[100,150],stress_T1_Tphi_us=[50,75],stress_gain_error=.01,stress_detuning_MHz=.02,limitations='full higher-ladder leakage and energy unverified; static passive coupler candidate rejected; no Maxwell extraction or fabrication.'))
(ROOT/'device/design_r24.json').write_text(json.dumps(cfg,indent=2))
