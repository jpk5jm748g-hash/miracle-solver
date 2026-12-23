"""Energy containment and calibration requirements, reference fault-envelope model.
The rail reservoir bound assumes an initially unenergized fault source, prompt isolation,
and the stated inductances. It is not an electronics safety certification.
"""
from fractions import Fraction as F
from r13_field import sqrt,e
from pathlib import Path
import json, math
h=json.load(open('r13_hardware.json'));p=json.load(open('r12_design_results.json'))
L=[F(str(x['L_range_H'][1])) for x in h['rows']];ilim=F(52,100)
# Use the sum of individual inductive energies only for decoupled axes.
# For arbitrary passive mutual inductance, |Mij|<=sqrt(Li Lj), giving the bound below.
E_uncoupled=sum(L)*ilim**2/2
E_all=(sum(sqrt(e(l))[1] for l in L)*ilim)**2/2
# A single rail must safely accept the energy even when all axes fail at once.
# Increase reservoir from 470 to 1500 uF nominal; min -20% tolerance.
Cmin=F(1200,10**6);Vinit=F(2754,100)
Vtop=sqrt(e(Vinit**2+2*E_all/Cmin))[1]
assert Vtop<F(295,10)
# worst required slow-ramp extra amplifier power due to inductive term, on top of R13 static estimate.
# In abnormal rapid reversal the linear SOA is not certified; independent trip/rail clamp is mandatory.
extra=F(1,2)*F(1,2)*max(L)
# Center error budget. 20-bit DAC full-scale current span 1 A; include INL separately.
g=[F(str(x)) for x in p['gains_T_A']];lsb=[x*10**9/2**20 for x in g];q=sqrt(e(sum(x*x for x in lsb)))[1];dac=q*F(3,2)*F(101,100) # acceptance: actual gain map norm relative to nominal <= 1.01
center_remaining=F(3,2)-dac;assert center_remaining>0
# Explicit calibration matrix perturbation condition (relative 2-norm).
# y=G i+b, measured Ghat with ||(G-Ghat) Ghat^-1|| <= epsG;
# then residual <= epsG*130000 nT, plus separately allocated offsets.
epsG=F(3,10**6);gcal=epsG*130000
# center residual allocated under deterministic absolute errors; this is a requirement, not achieved hardware data.
# residual beyond DAC errors: gain (0.39 nT) + offset/probe/drift (0.30 nT).
offset=F(28,100);assert dac+gcal+offset<F(3,2)
out=dict(uncoupled_energy_J=float(E_uncoupled),arbitrary_passive_mutual_energy_upper_J=float(E_all),reservoir_nominal_uF=1500,reservoir_min_uF=1200,rail_initial_max_V=float(Vinit),rail_after_dump_upper_V=float(Vtop),slow_ramp_extra_dissipation_W=float(extra),DAC_quantization_vector_nT=float(q/2),DAC_INL_vector_nT=float(q),DAC_gain_map_allowance=1.01,DAC_sum_nT=float(dac),center_remaining_nT=float(center_remaining),relative_calibration_matrix_error_max=float(epsG),gain_error_nT=float(gcal),offset_probe_drift_allocation_nT=float(offset),center_subbudget_total_nT=float(dac+gcal+offset),status='conditional model bounds; fault trip response, clamp forward voltage, actual reservoir ESR, rail absorber and SOA require hardware validation')
Path('r13_protection.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
