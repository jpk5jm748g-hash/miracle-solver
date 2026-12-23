"""Outward interval certificates for R04 memory, series stack, quantum toy bath,
and conditional process interface. No external circuit solver in this script.
"""
import json,math
from pathlib import Path
from mpmath import iv
iv.dps=50; I=iv.mpf; ROOT=Path(__file__).resolve().parents[1]
a=I('6.62607015e-34')/(4*iv.pi*I('1.602176634e-19'));kb=I('1.380649e-23');T=I('4.2');beta=I('.5')
def pd(A,B,C):
    assert A.a>0 and C.a>0 and (A*C-B*B).a>0,(A,B,C)
def interval(x):
    l,u=x.strip('[]').split(',');return I([l.strip(),u.strip()])+I(['-1e-42','1e-42'])
# Avoid enlarging tiny physical values with an absolute serialization margin.
def enclosing(x):
    l,u=x.strip('[]').split(',');z=I([l.strip(),u.strip()]);return z+abs(z)*I(['-1e-40','1e-40'])
# Series composition of the already interval-checked R02 single cell.
base=json.loads((ROOT/'data/driven_certificate.json').read_text())
per=enclosing(base['single_junction']['per_cycle_failure_upper']);assert (3*per).b<I('4.665e-13').a
phys=base['dimensional_example'];nomheat=3*enclosing(phys['nominal_drive_heat_J']);nomv=3*enclosing(phys['nominal_peak_V']);rate=enclosing(phys['rate_Hz']);nomwall=nomheat*I(300)/T
series={'n':3,'per_cycle_bound':str((3*per).b),'nominal_heat_J':str(nomheat),'nominal_carnot_wall_contribution_J':str(nomwall),'nominal_stack_peak_V':str(nomv),'rate_Hz':str(rate),'source_abs_current_A_upper':phys['nominal_drive_peak_abs_A_upper'],'scope':'Three ideal series RCSJs with common prescribed current, no receivers, exact marginal R02 contracts. Nominal heat only, not actual stochastic wall energy.'}
# Repeated half-flux memory with bounded idle current perturbation and a
# conditionally sub-Gaussian readout. Positive and negative wells are mirrored.
lo_root=I('1.89549426703');hi_root=I('1.89549426704')
assert (lo_root-2*iv.sin(lo_root)).b<0 and (hi_root-2*iv.sin(hi_root)).a>0
x=I([lo_root.a,hi_root.b]);D=I('1.1');r=I('.3');R=I('.55');S=I('.5');H=I(240)
assert (x-D).a>0 and (x+D).b<iv.pi.a
U=lambda y:iv.cos(y)+y*y/4
m=(iv.sin(x-D)-(x-D)/2)/D;M=((x+D)/2-iv.sin(x+D))/D
m0=I('.287');M0=I('1.23');assert m.a>m0.b and M.b<M0.a
B=min((U(x-D)-U(x)).a,(U(x+D)-U(x)).a);assert B>I('.2789').b
B0=I('.2789');g=I('.06');ell=I('.44');ell2=I('.42');c=I('.03');lo=I('.196');hi=I('.686');w12=g/iv.sqrt(2)
pd(m0/2+g-lo,w12,I('.5')-lo);pd(hi-M0/2-g,-w12,hi-I('.5'))
pd(2*g*m0-ell*(2*g)**2-c*(M0/2+g),-ell*2*g*iv.sqrt(2)-c*w12,2*(1-2*g)-2*ell-c*I('.5'))
Ic=I('.002');Rsh=I('.025');theta=kb*T/(a*Ic);tau=a/(Ic*Rsh);mu=I('.458');assert mu.a>(iv.sqrt(I('2.125'))-1).b
V=4*theta*(iv.exp(2*mu*S)-1)/(2*mu);q=I('.6');lam=(1-q)/(2*V)
drive=iv.exp(-lam*R**2-I('.5')*iv.ln(q)+lam*iv.exp(2*mu*S)*r**2/q)
# Readout perturbation |h| <= h0 in dimensionless current, idle only.
h0=I('.002');d=I('.1');le=(1-d)/theta;extra=h0**2/(4*(ell-ell2));energy0=I('.75')*R**2
exit_terms=[];return_terms=[]
for length in [H,H+S]:
    pe=iv.exp(le*(energy0-B0+(theta/beta+h0**2/(4*d))*length))
    pr=iv.exp(-ell2*lo*r*r/theta+ell2*hi*R**2*iv.exp(-c*length)/theta+(ell2/theta)*(theta/beta+extra)*(1-iv.exp(-c*length))/c)
    exit_terms.append(pe);return_terms.append(pr)
# Worst case write or hold (hold starts at smaller r but uses same R energy bound).
sigma=I('.2');read=iv.exp(-(x-r)**2/(2*sigma**2));total=drive+max(z.b for z in exit_terms)+max(z.b for z in return_terms)+read
assert total.b<I('1e-12').a
mem={'Ic_A':str(Ic),'R_ohm':str(Rsh),'C_F':str(beta*a/(Ic*Rsh**2)),'L_H':str(2*a/Ic),'theta':str(theta),'period_s':str((S+H)*tau),'rate_Hz':str(1/((S+H)*tau)),'m':str(m),'M':str(M),'local_barrier_lower':str(B0),'drive_bound':str(drive.b),'idle_exit_max':str(max(z.b for z in exit_terms)),'reset_max':str(max(z.b for z in return_terms)),'read_bound':str(read.b),'total_upper':str(total.b),'read_sigma_rad':str(sigma),'backaction_abs_A_bound':str(h0*Ic),'nominal_write_heat_J':str(a*Ic*(2*x)**2*I('1.2')/S),'scope':'Classical white-noise model, known prepared previous bit, exact write control, idle perturbation bounded adaptively, final conditionally sub-Gaussian readout; no calibrated hardware.'}
# Exact infinite-mode one oscillator benchmark, plus rigorous Fock cutoff
# bound for the truncated-Hamiltonian comparison using Dyson path lengths.
rr=I('.1');gg=I('.02');t=I(1);N=12
exponent=8*gg**2*iv.sin(t/2)**2*(1+rr)/(1-rr);exact=(1-iv.exp(-exponent))/2
thermal_tail=rr**N; hop=2*gg*iv.sqrt(I(N))*t;assert hop.b<1
weighted=I(0)
for n in range(N):
    d=N-1-n
    tail=I(1) if d==0 else hop**d/math.factorial(d)/(1-hop/(d+1))
    amp=min(I(1).b,tail.b);pn=(1-rr)*rr**n/(1-thermal_tail);weighted+=pn*amp**2
cutoff=gg*iv.sqrt(I(N))*t*iv.sqrt(weighted)+thermal_tail
assert cutoff.b<I('1e-5').a
quant={'exact_wrong_bit_probability':str(exact),'thermal_omitted_mass':str(thermal_tail),'finite_Fock_event_error_bound':str(cutoff.b),'Fock_dimension':N,'coupling_over_omega':str(gg),'omega_t':str(t),'thermal_ratio':str(rr),'scope':'Exact Gaussian oscillator model with transverse two-state effective coupling; full JJ Hamiltonian and physical detector calibration not provided.'}
# Conditional process-window exclusion for the sufficient R04 tube certificate.
tube=json.loads((ROOT/'data/r04_tube_certificate.json').read_text());req=enclosing(tube['best']['min_Ic_upper_A']);chosen=enclosing(tube['best']['chosen_Ic_A']);Vc=I('.0005');kap=I('.4');Lmin=I('1e-13');Jmax=I('.0006') # A/um2 illustrative upper current density
Imax=a/(kap*Lmin);assert req.a>Imax.b
proc={'illustrative_Lmin_H':str(Lmin),'max_Ic_A_from_Lmin':str(Imax),'best_certificate_threshold_A':str(req),'chosen_JJ_area_lower_mm2_at_Jmax':str(chosen/Jmax/I('1e6')),'Jmax_A_per_um2':str(Jmax),'scope':'Excludes sufficiency criterion in the declared scaling family under an illustrative Lmin, not physical feasibility or a technology-wide lower bound on actual BER.'}
out={'series':series,'memory':mem,'quantum':quant,'process_window':proc}
(ROOT/'data/r04_interfaces.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
