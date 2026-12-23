"""Exact rational frozen-rate endpoint checks and reduced RF/pump design audit."""
from pathlib import Path
from fractions import Fraction as F
import json,math
import numpy as np
from scipy.constants import h,c,k
from scipy.optimize import brentq
P=Path(__file__).resolve().parents[1];x=json.loads((P/'data/results_v11.json').read_text());d=json.loads((P/'data/design_v11.json').read_text());g=json.loads((P/'data/fields_v11.json').read_text());o=d['operation'];W=F(5);im=F(str(x['im_MHz']));io=F(str(x['io_MHz']));du=F(str(o['T_limit_K']))**4-F(str(o['bath_K']))**4;R=F(str(x['R4']));p_cw=F(str(x['Pcw_W']));rows=[]
for t in x['targets']:
 e,f,j=map(lambda k:F(str(t[k])),['em_MHz','eo_MHz','J_MHz']);a=e+im;b=f+io;y=j*j;v=4*e*f*y/max((a*b+y)**2,(a*b+y-W*W)**2+W*W*(a+b)**2);assert v>=F(str(t['target']));nu=F(1,10)*im/e;assert nu<=F(str(o['noise_cap_input'])) or t['target']==.5
 E=F(str(t['P_heat_peak_W']))*(F(str(o['pulse_plateau_s']))+F(str(o['pulse_ramp_s'])));L=F(str(o['pulse_plateau_s']))+2*F(str(o['pulse_ramp_s']));cmin=max(F(0),(E-du/R*L)/du)
 rows.append({'target':t['target'],'exact_eta_band_at_frozen_rates':float(v),'fraction':str(v),'noise_upper_n_le_0p1':float(nu),'exact_heat_capacity_necessary_J_K4':float(cmin),'minimum_capacity_fraction':str(cmin),'pulse_absorbed_energy_J':float(E),'local_fraction_needed_for_CW':float(p_cw/F(str(t['P_heat_peak_W']))),'cold_stage_fraction_needed_for_CW':o['cold_budget_W']/t['P_heat_peak_W']})
# Retune LC for the 95% pulse design, unloaded optical port. Exact admittance pole check.
t=x['targets'][1]; C=g['electrostatic'][-1]['C_total_F'];w=2*math.pi*o['f_m_Hz'];Z=50.;em=t['em_MHz'];i=x['im_MHz']
def vals(cc):
 Y=1/(Z+1/(1j*w*cc));L=1/(w*(w*C+Y.imag));z=w*Z*cc;Bp=cc*(1-z*z)/(1+z*z)**2;ce=.5*(C+1/(w*w*L)+Bp);return Y,L,ce
cc=brentq(lambda cc:vals(cc)[0].real/vals(cc)[2]-4*math.pi*em*1e6,1e-21,1e-12,xtol=1e-26);Y,L,ce=vals(cc);Ri=1/(4*math.pi*i*1e6*ce);poles=np.roots([cc*Z*C,C+cc+cc*Z/Ri,1/Ri+cc*Z/L,1/L]);pole=poles[np.argmax(poles.imag)];assert max(p.real for p in poles)<0
net=f'''QMOT V11 unloaded RF design, no layout parasitics beyond nominal C
V1 in 0 AC 1
Rport in port 50
Cc port tank {cc:.17g}
Ct tank 0 {C:.17g}
Lt tank 0 {L:.17g}
Ri tank 0 {Ri:.17g}
.control
ac lin 10001 4.8G 5.2G
wrdata rf_v11_response.txt frequency v(tank)
quit
.endc
.end
''';(P/'code/rf_pulse_v11.cir').write_text(net)
# Flagged two-rail capacity lower bound for two independent identical copies of the simulated mode.
e=x['pulse_fine']['eta'];N=x['pulse_fine']['N_out'];G=1+N;tr=e/G;D=tr+2*(1-tr)*N;q=D/G**3;v=tr/D;pr=[v+(1-v)/4]+[(1-v)/4]*3;H=-sum(y*math.log2(y) for y in pr);ic=max(0,(2*q-1)-q*H)
rf={'C_total_F':C,'C_coupling_F':cc,'L_H':L,'R_internal_ohm':Ri,'effective_C_F':ce,'pole_frequency_Hz':pole.imag/(2*math.pi),'pole_halfwidth_Hz':-pole.real/(2*math.pi),'target_halfwidth_Hz':(em+i)*1e6,'scope':'calculated lumped network, actual layout not extracted; netlist supplied but not executed in ngspice'}
out={'scope':'exact rational frozen-decimal rates only; no manufacturing robustness or experimental channel certification','rows':rows,'rf':rf,'pulse_dualrail_independent_copy_model':{'success':q,'visibility':v,'unconditional_Bell_fidelity':q*(v+(1-v)/4),'coherent_information_lower_qubits_per_pair':ic,'scope':'two independent identical pulse modes, no additional pump-sharing or power feasibility claimed'}};(P/'data/channel_certificate_v11.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
