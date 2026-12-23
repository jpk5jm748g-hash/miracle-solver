import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Circle
from design_r07 import *
from scipy.constants import physical_constants, c
from pathlib import Path
import json
f=ROOT
Phi0=physical_constants['mag. flux quantum'][0]
cal=json.loads((ROOT/'refined_r07.json').read_text())['calibration'] if (ROOT/'refined_r07.json').exists() else {'flux_Phi0':phi,'dwell_ns':42.6}
pulse_phi=cal['flux_Phi0']
Cd=.05; M=2e-12; Z=50.; fr=[6.5,6.8]; gr=.03; linewidth=.002; eps_eff=6.; jc=1e6
readout=[]
for fq,ff in zip([FS,F0],fr):
    delta=fq-ff; alpha=(E1[2]-2*E1[1]) if fq==FS else (E0[2]-2*E0[1]); chi=gr**2*alpha/(delta*(delta+alpha)); purcell=2*np.pi*linewidth*1e9*(gr/delta)**2
    readout.append({'f_GHz':ff,'g_MHz':30,'kappa_over_2pi_MHz':2,'chi_MHz':chi*1000,'Tpurcell_us_unfiltered':1e6/purcell,'Q_loaded':ff/linewidth,'quarter_wave_mm_assumed':c/(4*ff*1e9*np.sqrt(eps_eff))*1e3})
res={'drive_cap_fF':Cd,'flux_mutual_H_assumed':M,'flux_peak_A':pulse_phi*Phi0/M,'line_Z_ohm':Z,'readout':readout,'junction_area_b_um2_assumed':(4*np.pi*e*EJb*1e9)/jc*1e12,'junction_area_S_each_um2_assumed':(2*np.pi*e*EJs*1e9)/jc*1e12,'readout_capacitance_note':'Requires distributed EM extraction; included as a target in total ground capacitance, not separately verified.','effective_dielectric_constant_assumed':eps_eff,'Jc_A_m2_assumed':jc}
(f/'hardware_r07.json').write_text(json.dumps(res,indent=2)+'\n')
fig,ax=plt.subplots(figsize=(11.7,8.3));ax.set_xlim(0,12);ax.set_ylim(0,8);ax.axis('off'); dark='#17354c'; blue='#2278a5'; orange='#b5682c'; gray='#596671'
ax.text(.45,7.55,'NAT R07 | Flux-tuned transmon energy-transfer cell',fontsize=19,fontweight='bold',color=dark)
ax.text(.45,7.15,'Lumped circuit + control and calorimetry interfaces  •  engineering reference, not fabrication mask',fontsize=10,color=gray)
def wire(x,y,X,Y,color=dark,lw=1.8):ax.plot([x,X],[y,Y],color=color,lw=lw,solid_capstyle='round')
def cap(x,y,X,Y):
    if y==Y:
        m=(x+X)/2;wire(x,y,m-.08,y);wire(m+.08,y,X,Y);wire(m-.08,y-.22,m-.08,y+.22);wire(m+.08,y-.22,m+.08,y+.22)
    else:
        m=(y+Y)/2;wire(x,y,x,m+.08);wire(x,m-.08,X,Y);wire(x-.22,m+.08,x+.22,m+.08);wire(x-.22,m-.08,x+.22,m-.08)
def ground(x,y):
    wire(x,y,x,y-.14);wire(x-.23,y-.14,x+.23,y-.14);wire(x-.15,y-.21,x+.15,y-.21);wire(x-.07,y-.28,x+.07,y-.28)
def jj(x,y1,y2):
    m=(y1+y2)/2;wire(x,y1,x,m+.17);wire(x,m-.17,x,y2);ax.add_patch(Rectangle((x-.17,m-.17),.34,.34,fill=False,lw=1.7,ec=dark));wire(x-.12,m-.12,x+.12,m+.12);wire(x+.12,m-.12,x-.12,m+.12)
def block(x,y,w,h,t,sub):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.05,rounding_size=.1',fc='#edf3f7',ec=blue,lw=1.2));ax.text(x+w/2,y+h*.64,t,ha='center',va='center',fontsize=10,fontweight='bold',color=dark);ax.text(x+w/2,y+h*.27,sub,ha='center',va='center',fontsize=8,color=gray)
# circuit
for x in [3.2,8.7]:
    ax.add_patch(Circle((x,5.1),.045,fc=dark));wire(x,5.1,x,5.6);wire(x,5.1,x-1.1,5.1);cap(x-1.1,5.1,x-1.1,3.7);ground(x-1.1,3.7);ax.text(x-1.1-.27,4.4,'$C_\\mathrm{g}$',ha='right',va='center',fontsize=10,color=dark)
cap(3.2,5.1,8.7,5.1);ax.text(5.95,5.43,f'$C_c$ = {Cc:.3f} fF',ha='center',fontsize=11,color=blue)
wire(3.2,5.1,3.2,4.9);wire(3.2,4.9,3.75,4.9);wire(3.2,4.9,2.85,4.9);jj(2.85,4.9,3.7);jj(3.75,4.9,3.7);wire(2.85,3.7,3.75,3.7);ground(3.2,3.7);ax.annotate(r'$\Phi_S(t)$',xy=(3.3,4.35),xytext=(4.2,4.35),arrowprops=dict(arrowstyle='->',color=orange),color=orange,fontsize=11)
jj(8.7,5.1,3.7);ground(8.7,3.7)
ax.text(3.2,5.82,'S: tunable source 5.5 → 5.0 GHz',ha='center',fontsize=11,fontweight='bold',color=dark);ax.text(8.7,5.82,'B: storage 5.0 GHz',ha='center',fontsize=11,fontweight='bold',color=dark)
cap(.75,5.1,2.1,5.1);ax.text(.75,5.43,'XY-S / 50 Ω',fontsize=9,color=blue);ax.text(1.33,4.70,'0.05 fF',ha='center',fontsize=8)
cap(8.7,5.1,10.95,5.1);ax.text(10.95,5.43,'XY-B / 50 Ω',ha='right',fontsize=9,color=blue);ax.text(10,4.70,'0.05 fF',ha='center',fontsize=8)
ax.text(3.2,3.17,f'SQUID: 2 × {(2*np.pi*e*EJs*1e18):.2f} nA',ha='center',fontsize=9);ax.text(8.7,3.17,f'JJ: {(4*np.pi*e*EJb*1e18):.2f} nA',ha='center',fontsize=9)
block(.55,1.86,2.45,.76,'Microwave AWG / IQ','40 ns shaped inversion');block(3.36,1.86,2.45,.76,'Flux AWG / filter',f'0 ↔ {pulse_phi:.5f} Φ₀ / 20 ns');block(6.17,1.86,2.45,.76,'Dispersive readout','6.5 / 6.8 GHz + filters');block(8.98,1.86,2.45,.76,'50 mK thermal stage','T₁ / leakage / line power')
ax.text(.6,1.31,f'Circuit targets: Cg = {Cg:.3f} fF each  |  EC/h = 250 MHz  |  on-resonance g/2π = 5 MHz',fontsize=10,color=dark)
ax.text(.6,.93,f'Cycle: invert S 40 ns → ramp 20 ns → exchange {cal["dwell_ns"]:.3f} ns → ramp 20 ns → store → extract/reset',fontsize=10,color=dark)
ax.text(.6,.47,'Readout coupling, package modes, flux crosstalk, attenuation and cryogenic heat must be extracted or measured; no GDS sign-off.',fontsize=9,color=gray)
fig.savefig(f/'device_blueprint_r07.pdf',bbox_inches='tight');fig.savefig(f/'device_blueprint_r07.svg',bbox_inches='tight');plt.close(fig)
