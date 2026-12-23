#!/usr/bin/env python3
"""Circuit, signal transfer and facility interface arithmetic (not hardware validation)."""
import json, math, platform, sys
import numpy as np, scipy
from pathlib import Path
P=Path(__file__).resolve().parent;D=json.load(open(P/'r05_exact.json'));old=json.load(open(P/'system_ledger.json'));ro=json.load(open(P/'continuous_readout.json'));g=json.load(open(P/'r04_gate.json'));r=np.load(P/'r04_codebook.npz');f=r['tones_Hz'];flux=float(r['photonflux']);h=6.62607015e-34;e=1.602176634e-19;k=1.380649e-23;T=420e-9;period=1059.154943e-9;rate=1/period;df=f[None,:]-f[:,None];G=T*np.exp(1j*np.pi*df*T)*np.sinc(df*T);a=np.sqrt(h*f*flux);Eread=4*float(np.real(a@G@a));oldP=ro['total_incident_read_energy_J']*old['input_rates']['read_per_qubit_Hz'];newP=Eread*rate;dP=newP-oldP
# The inherited read attenuation chain is [100,100,1000] at [4.2K,.1K,.02K].
# All incident chip energy is booked as cold load in the inherited conservative ledger.
# Net heat multipliers: 9900000 at 4K, 99000 at 100 mK, 1000 at MXC.
mult=np.array([0.,99*100*1000,0.,99*1000,1000.]);assert mult.sum()==1e7
for x in D['thermal']:
 q=np.array(x['heat_W'])+mult*dP;m=np.array(old['robust_capacity_W'])-q;x['read_rate_Hz']=rate;x['heat_full_round_W']=q.tolist();x['margin_full_round_W']=m.tolist();x['edge_4K_mW_full_round']=m[1]*1e3/144;x['edge_20mK_nW_full_round']=m[-1]*1e9/144;x['exergy_full_round_W']=float(np.dot(q,300/np.array([45,4.2,.9,.1,.02])-1));x['allocated_wall_with_probe_increment_W']=x['baseline_wall_W']+1e7*dP
# Whitening is a contraction from continuous output L2 to normalized mean coefficients; exact code center quantization allowance.
quant=math.sqrt(12)*.5e-6;normfactor=math.sqrt(flux*1e-9*6.5e9/f.max());rms=(.01-quant)/(normfactor*math.sqrt(420))
lam=g['numeric'][-1]['lambda_GHz'];Ebridge=4*lam;c=.8292431492647234;EJ=15.34756270;EC=.22311025;Cq=e*e/(2*h*EC*1e9)
pth=1/(math.exp(h*5e9/(k*.02))+1)
out=dict(readout=dict(E_read_J=Eread,rate_Hz=rate,old_probe_W=oldP,new_probe_W=newP,delta_probe_W=dP,normalized_output_RMS_mismatch_budget=rms,quantization_norm_bound=quant,normfactor=normfactor),thermal=D['thermal'],coupler=dict(lambda_GHz=lam,bridge_each_EJ_GHz=Ebridge,bridge_each_Ic_nA=4*math.pi*e*Ebridge*1e9*1e9,local_EJ_at_peak_GHz=EJ-Ebridge+lam*(1-c),effective_Cq_fF=Cq*1e15,example_each_Cb_fF=1.,differential_cap_loading_fraction=1e-15/Cq),thermal_equilibrium=dict(p_exc=pth,any48_independent=1-(1-pth)**48,union_upper=48*pth),environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),scope='Scenario arithmetic, not measured device. Six shared synchronous controls; arbitrary addressability, gate flux power, added controllers, package and refrigerator transfer remain absent.')
(P/'r05_interfaces.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='thermal'},indent=2))
