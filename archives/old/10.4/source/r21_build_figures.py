from pathlib import Path
import math, csv, hashlib, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrowPatch, Circle
import qrcode
from PIL import Image, ImageOps, ImageDraw, ImageFont

ROOT=Path(__file__).resolve().parents[1]
FIG=ROOT/'figures'; FIG.mkdir(exist_ok=True)
BLUE='#173354'; MID='#3C617C'; TEAL='#137E79'; PALE='#E9F2F5'; LT='#F5F8FA'; ORANGE='#A05B24'; RED='#A43F47'; BLACK='#172A40'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.labelcolor':BLACK,'text.color':BLACK})

def block(ax,x,y,w,h,title,detail='',fill=LT,ec=BLUE,fs=10):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.02,rounding_size=0.11',linewidth=1.5,edgecolor=ec,facecolor=fill))
    ax.text(x+w/2,y+h*.64,title,ha='center',va='center',fontsize=fs,fontweight='bold',color=BLACK)
    if detail: ax.text(x+w/2,y+h*.25,detail,ha='center',va='center',fontsize=8.3,color=MID)

def arrow(ax,x1,y1,x2,y2,color=TEAL,ls='-',lw=1.8,style='-|>'):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle=style,mutation_scale=13,color=color,linewidth=lw,linestyle=ls))

# Detailed full optical I/O wiring, no fabricated traces asserted.
fig,ax=plt.subplots(figsize=(15.3,8.25)); fig.patch.set_facecolor('white')
ax.set_xlim(0,16);ax.set_ylim(0,9);ax.axis('off')
ax.text(.35,8.66,'SYSTEM-LEVEL OPTICAL AND ELECTRONIC PORT MAP',size=19,weight='bold',color=BLUE)
ax.text(.35,8.25,'Signal-level experimental specification  |  non-superconducting detectors  |  NOT a PCB/GDS fabrication drawing',size=10.2,color=MID)
for y,l in [(6.45,'NODE A'),(4.50,'NODE B')]:
 ax.text(.40,y+1.1,l,color=BLUE,fontsize=11,weight='bold')
 coords=[(.55,1.54,'Ion memory','854 nm; RF/laser'),(2.35,1.90,'PPLN / Sagnac','854 + 1904 -> 1550'),(4.55,2.08,'Gaussian + 3 SiN rings','theta_1, theta_2, theta_3'),(6.93,1.65,'Two-rail echo','D2 S D1'),(8.88,1.40,'Installed fiber','1550 nm / OTDR')]
 for x,w,title,detail in coords:
  block(ax,x,y,w,.84,title,detail,PALE if 'ring' in title else LT,TEAL if 'ring' in title else BLUE,9)
 for x,w,*_ in coords[:-1]:
  nextx=coords[[q[0] for q in coords].index(x)+1][0]
  arrow(ax,x+w,y+.42,nextx,y+.42)
 arrow(ax,10.28,y+.42,11.40,4.00,color=TEAL)
ax.text(2.48,4.22,'1904-nm pump enters QFC; pump-rejection filtering is mandatory',fontsize=8.7,color=ORANGE)
block(ax,11.45,3.45,2.13,1.37,'Partial optical BSM','50:50 BS + InGaAs D1/D2',fill='#F2EDE7',ec=ORANGE,fs=10)
block(ax,13.85,3.48,1.62,1.30,'TDC / FPGA','TTL; gated tags',fill=PALE,ec=TEAL,fs=10)
arrow(ax,13.58,4.14,13.85,4.14,color=ORANGE)
block(ax,1.25,1.50,3.33,1.05,'Local stabilizer readout','5 data + flags + verification rounds',fill=LT,ec=BLUE,fs=11)
block(ax,6.06,1.52,3.4,1.01,'Three-phase RF / optical drivers','DAC + calibrated active A-C coupling',fill=LT,ec=BLUE,fs=10)
arrow(ax,14.65,3.48,14.65,1.99,color=MID,ls='--');arrow(ax,14.65,1.99,9.48,1.99,color=MID,ls='--')
arrow(ax,13.89,3.64,13.89,1.00,color=MID,ls='--');arrow(ax,13.89,1.0,4.57,1.0,color=MID,ls='--');arrow(ax,4.57,1.0,4.57,1.50,color=MID,ls='--')
arrow(ax,7.67,2.54,7.67,4.25,color=MID,ls='--')
ax.text(.48,.57,'Solid teal arrows: photon/optical channels   |   blue-gray dashed arrows: classical triggers and control',fontsize=10,color=TEAL)
ax.text(.48,.29,'Model classes: optical interference differs from memory-assisted repeating; source, conversion and timing remain unmeasured.',fontsize=9,color=MID)
fig.savefig(FIG/'r21_physical_port_map.pdf',bbox_inches='tight');fig.savefig(FIG/'r21_physical_port_map.png',dpi=180,bbox_inches='tight');plt.close(fig)

# Two-rail path and active CD coupling, labels explicitly represent required hardware interaction.
fig,ax=plt.subplots(figsize=(12.7,6.5));ax.set_xlim(0,13);ax.set_ylim(0,7);ax.axis('off')
ax.text(.4,6.62,'THREE-MODE ACTIVE DARK-STATE MODULE: FUNCTIONAL COUPLINGS',fontsize=17,weight='bold',color=BLUE)
ax.text(.4,6.20,'Required quantum Hamiltonian channels, not a fabricated mask layout',color=MID,size=10)
centers={'A':(2.3,3.8),'B':(6.5,3.8),'C':(10.7,3.8)}
for mode,(x,y) in centers.items():
 fc=PALE if mode!='B' else '#FBEDEB'
 ax.add_patch(Circle((x,y),.76,facecolor=fc,edgecolor=TEAL if mode!='B' else RED,lw=2.2))
 ax.text(x,y+.09,'Mode '+mode,ha='center',va='center',fontsize=12,weight='bold')
 ax.text(x,y-.30,'protected' if mode!='B' else 'lossy',ha='center',fontsize=9,color=MID)
arrow(ax,3.09,3.8,5.68,3.8,color=TEAL,lw=2.6)
arrow(ax,7.30,3.8,9.90,3.8,color=TEAL,lw=2.6)
ax.text(4.38,4.16,'g(t) sin(theta)',ha='center',fontsize=10,color=TEAL)
ax.text(8.60,4.16,'g(t) cos(theta)',ha='center',fontsize=10,color=TEAL)
ax.add_patch(FancyArrowPatch((2.40,4.66),(10.62,4.66),connectionstyle='arc3,rad=-0.18',arrowstyle='<|-|>',mutation_scale=17,color=ORANGE,linewidth=3.0))
ax.text(6.5,5.82,'ACTIVE A <-> C:  i * theta_dot(t)  (phase-quadrature drive)',color=ORANGE,size=11,weight='bold',ha='center')
arrow(ax,6.5,3.04,6.5,1.85,color=RED,lw=2.3)
ax.text(6.76,2.34,'kappa_B > 0 (environment)',color=RED,fontsize=10)
block(ax,.7,.65,4.0,.80,'Gaussian envelope & T^3 phase DAC','calibrate g(t), theta(t), phases',fill=PALE,ec=TEAL,fs=9.6)
block(ax,8.1,.65,4.25,.80,'A/C rail loss and drift monitors','endpoint loss prevents 100% survival',fill=LT,ec=BLUE,fs=9.3)
ax.text(6.5,.29,'Exact ideal trajectory: |D(t)> = cos(theta)|A> - sin(theta)|C>, with <B|D(t)> = 0',ha='center',fontsize=10,color=MID)
fig.savefig(FIG/'r21_cd_physical_couplings.pdf',bbox_inches='tight');fig.savefig(FIG/'r21_cd_physical_couplings.png',dpi=180,bbox_inches='tight');plt.close(fig)

# Postselection-fidelity bound: not measured.
r=np.logspace(-5,0,320)
fig,ax=plt.subplots(figsize=(8.7,5.4));
for f in [1.0,.999,.99]:ax.plot(r,f/(1+r),lw=2,label=f'F_true = {f:.3f}')
ax.axhline(.99,color=RED,ls='--',lw=1.4,label='0.99 acceptance target')
ax.set_xscale('log');ax.set_xlim(1e-5,1);ax.set_ylim(.45,1.015);ax.set_xlabel('False / true herald probability ratio  r = p_false / p_true')
ax.set_ylabel('Guaranteed accepted-state Bell fidelity lower bound')
ax.set_title('Exact worst-case herald contamination bound (not measured)')
ax.grid(True,alpha=.19,which='both');ax.legend(loc='lower left',fontsize=8)
fig.tight_layout();fig.savefig(FIG/'r21_herald_contamination.pdf');fig.savefig(FIG/'r21_herald_contamination.png',dpi=180);plt.close(fig)

# Pilot sampling bounded drift design objective graph.
v=np.logspace(1,5,280);phi=.03;dmax=2*phi/v
fig,ax=plt.subplots(figsize=(8.7,5.0));ax.loglog(v,1e6*dmax,lw=2,color=TEAL)
ax.axvline(1e3,ls='--',color=ORANGE,lw=1.3)
ax.scatter([1e3],[60],color=ORANGE,zorder=5)
ax.text(1100,73,'Example: 1e3 rad/s -> 60 us',fontsize=8.8,color=ORANGE)
ax.set_xlabel('Verified upper bound on drift speed  V (rad/s)')
ax.set_ylabel('Maximum pilot interval (microseconds)')
ax.set_title('Pilot-rate requirement under a verified Lipschitz drift bound')
ax.grid(True,which='both',alpha=.17);fig.tight_layout();fig.savefig(FIG/'r21_pilot_spacing.pdf');fig.savefig(FIG/'r21_pilot_spacing.png',dpi=180);plt.close(fig)

photos=[
 {'id':'PHOTO-01','name':'Real trapped-ion experimental apparatus','credit':'Y. Colombe / NIST, 11PML063 (2011)','page':'https://www.nist.gov/image/microwaveapparatusjpg','img':'https://www.nist.gov/sites/default/files/images/2017/01/23/microwave_apparatus.jpg','scope':'Beryllium-ion microwave apparatus, not the proposed calcium-ion node.'},
 {'id':'PHOTO-02','name':'Real ion-trap chip in laboratory mount','credit':'D. Slichter / NIST (2021)','page':'https://www.nist.gov/image/ion-chip-spotlight','img':'https://www.nist.gov/sites/default/files/images/2021/09/22/IMG_7084_-_pillbox_top_view.png','scope':'An existing ion-trap chip; not a chip made for the proposed 4-tool network.'},
 {'id':'PHOTO-03','name':'Published resonator frequency-converter micrograph','credit':'K. Srinivasan et al. / NIST, 16CNST003 (2016)','page':'https://www.nist.gov/image/nanophotonicfrequencyconverterjpg','img':'https://www.nist.gov/sites/default/files/images/photogallery/nanophotonic_frequency_converter.jpg','scope':'False-color SEM/infographic; not the proposed three-ring SiN chip.'},
]
PH=ROOT/'photo_sources';PH.mkdir(exist_ok=True)
style='''*{box-sizing:border-box}body{font:16px/1.56 system-ui,-apple-system,Segoe UI,sans-serif;margin:0;background:#edf3f6;color:#18324d}header{background:#193754;color:white;padding:45px max(22px,calc((100vw - 1100px)/2))}header p{max-width:900px;color:#d9e7f2}main{max-width:1120px;margin:32px auto;padding:0 22px}section{background:white;padding:25px;margin:23px 0;border-radius:10px;box-shadow:0 2px 15px #17335416}h1{font-size:31px;margin:0 0 12px}h2{font-size:23px;margin:0 0 12px}.photo{display:grid;grid-template-columns:1.05fr 1fr;gap:22px}.photo img{width:100%;max-height:430px;object-fit:contain;background:#f5f5f5;border:1px solid #d5e3ea}a{color:#136f79}small{color:#527083}.notice{border-left:5px solid #a05b24;padding:12px 16px;background:#fef8f0}@media(max-width:720px){.photo{grid-template-columns:1fr}}'''
parts=['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Actual institutional hardware photo index</title><style>'+style+'</style><header><h1>Verified real-component photo index</h1><p>Ion-photon quantum communication: existing institutionally documented hardware, not photographs of the proposed composite apparatus. The file is in the ZIP; its genuine source images load from NIST when connected to the internet.</p></header><main><section class="notice"><b>Image provenance:</b> no generated laboratory pictures are represented as real. NIST imagery is credited in each panel; no endorsement or claim of reproduction of NIST hardware is implied.</section>']
for p in photos:
 parts.append(f'<section><h2>{p["id"]} &mdash; {p["name"]}</h2><div class="photo"><a href="{p["page"]}"><img loading="lazy" src="{p["img"]}" alt="{p["name"]}"></a><div><p><b>Institutional photo credit:</b> {p["credit"]}</p><p><b>What the picture actually shows:</b> {p["scope"]}</p><p><a href="{p["page"]}">Original institutional image and metadata</a></p><p><a href="{p["img"]}">Original image file</a></p><small>The embedded online image is a remote original. It is not an offline image byte in this package.</small></div></div></section>')
parts.append('<section><b>Technical diagrams:</b> see paper.pdf and figures/r21_physical_port_map.pdf and figures/r21_cd_physical_couplings.pdf. They are original proposed functional schematics, not camera photographs or manufacturing masks.<p><a href="https://www.nist.gov/copyrights-disclaimers">NIST copyright and attribution guidance</a>.</p></section></main></html>')
(PH/'authentic_device_photographs.html').write_text('\n'.join(parts))
(PH/'r21_photo_provenance.json').write_text(json.dumps(photos,indent=2))

# QR photo index as an off-line vector PDF figure (images themselves remain at trusted NIST links).
fig,ax=plt.subplots(figsize=(10.6,3.95));ax.axis('off');ax.set_xlim(0,10.6);ax.set_ylim(0,4)
for i,p in enumerate(photos):
 x=.15+i*3.55
 qr=qrcode.make(p['page']).convert('RGB').resize((285,285))
 ax.imshow(qr,extent=(x+1.06,x+2.43,.75,2.38),interpolation='nearest')
 ax.text(x+1.73,2.91,p['id'],ha='center',weight='bold',color=BLUE,fontsize=10.8)
 ax.text(x+1.73,2.58,['NIST real ion apparatus','NIST real ion-trap chip','NIST resonator SEM'][i],ha='center',fontsize=8.4,color=BLACK)
 ax.text(x+1.73,.41,['Colombe/NIST (2011)','Slichter/NIST (2021)','Srinivasan et al./NIST (2016)'][i],ha='center',fontsize=7.8,color=MID)
ax.text(5.3,3.71,'INSTITUTION-VERIFIED REAL HARDWARE PHOTOGRAPHS  |  ORIGINAL LINKS',ha='center',color=BLUE,weight='bold',fontsize=11.5)
fig.savefig(FIG/'r21_institutional_photo_atlas_links.pdf',bbox_inches='tight');fig.savefig(FIG/'r21_institutional_photo_atlas_links.png',dpi=160,bbox_inches='tight');plt.close(fig)

# Engineering risk & measurement register with no manufactured data.
rows=[
 ('OPT-001','854 nm collection','source ion / fiber','optical power calibration + photon statistics','collection probability and polarization','UNMEASURED'),
 ('OPT-002','854/1904/1550 nm QFC','PPLN/Sagnac','wavelength-resolved counting and pump noise','eta_QFC, noise spectral density, pump rejection','UNMEASURED'),
 ('OPT-003','SiN three-ring','photon bus ports','VNA sweep and wavelength-resolved interferometry','S(omega,theta), group delay, insertion loss','UNFABRICATED'),
 ('OPT-004','A-C active bypass','electro-optic/ring ports','impulse response plus phase quadrature calibration','Hamiltonian drive shape, transfer rate, loss','UNFABRICATED'),
 ('OPT-005','Two-rail swap echo','2x2 port matrix','polarized coherent tomography','D2 S D1 vs wavelength, off-diagonal leakage','UNFABRICATED'),
 ('OPT-006','Installed telecom link','fiber A/Charlie and B/Charlie','OTDR + polarization / phase drift traces','loss distribution, dispersion, drift speed','UNMEASURED'),
 ('DET-001','InGaAs SPADs','gated photon ports','efficiency / dark / afterpulse / dead-time sweeps','eta_d, p_dark(gate), holdoff, time jitter','UNMEASURED'),
 ('ELE-001','FPGA/TDC','detector TTL to DAC and RF','time-tag calibration and latency verification','timing jitter, clock drift, dead-time gating','UNSELECTED'),
 ('ION-001','Five-qubit registers','ion RF/laser ports','native gate process measurements','leakage, diamond bound, correlated failures','UNMEASURED'),
 ('LOG-001','270-location Bell readout','syndrome and flags','complete two-site Clifford propagation','36,125 unverified pairs of 36,315','INCOMPLETE'),
 ('SEC-001','Composable security','Z/X/decoy event records','finite-key proof with leak_EC','epsilon_sec, epsilon_cor, key length','UNDEFINED')]
with (ROOT/'manufacturing_entry'/'r21_interface_verification_register.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['id','module','physical_ports','required_measurement','recorded_output','status']);w.writerows(rows)
with (ROOT/'manufacturing_entry'/'r21_traceable_signal_nets.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['net_id','source','destination','signal_kind','value_or_wavelength','verification'])
 nets=[('O1','ion_A','QFC_A','single_photon','854 nm','spectral+pol filtering'),('O2','QFC_A','ring_A1','telecom_photon','1550 nm','QFC insertion loss'),('O3','ring_A1','ring_A2','waveguide','1550 nm','S-matrix'),('O4','ring_A2','ring_A3','waveguide','1550 nm','S-matrix'),('O5','ring_A3','A/C_active_coupling','guided_photon','1550 nm','CD coupling pulse'),('O6','active_coupling_A','rail_echo_A','dual_rail','1550 nm','crossed echo'),('O7','rail_echo_A','installed_fiber_A','optical','1550 nm','OTDR'),('O8','installed_fiber_A','BSM','telecom_photon','1550 nm','mode overlap'),('O9','installed_fiber_B','BSM','telecom_photon','1550 nm','mode overlap'),('O10','BSM','SPAD1/SPAD2','optical','1550 nm','gated detection'),('E1','SPAD1/SPAD2','TDC_FPGA','TTL','logic pulses','clock/time tag'),('E2','TDC_FPGA','phase_DAC','digital','phase commands','control loop'),('E3','phase_DAC','ring1/2/3','analog/electrooptic','theta1/2/3','phase V/pi'),('E4','phase_DAC','A/C_active_coupler','quadrature_drive','theta_dot','impulse response'),('E5','FPGA','ion_gate_controller','classical','herald/syndrome','latency'),('P1','1904nm_pump_A','QFC_A','pump','1904 nm','power stability + ASE filtering')]
 w.writerows(nets)

# Model-only calculations; exact formulas and boundary tests.
def fidelity_bound(p_true,p_false,Ftrue):
 if p_true<0 or p_false<0 or not 0<=Ftrue<=1 or p_true+p_false<=0: raise ValueError
 return p_true*Ftrue/(p_true+p_false)
assert abs(fidelity_bound(1e-3,1e-5,.995)-(.995/1.01))<1e-15
assert abs(fidelity_bound(1,0,.998)-.998)<1e-14
max_r=.999/.99-1
assert abs(max_r-0.009090909090909)<1e-13
r_ex=.01;f_ex=.995
res={'F_true':f_ex,'p_true':1e-3,'p_false':1e-5,'F_accepted_min':fidelity_bound(1e-3,1e-5,f_ex),'max_false_over_true_for_F_accepted_0p99_when_F_true_0p999':max_r,'phase_target_rad':.03,'drift_speed_assumed_rad_s':1000.,'pilot_max_spacing_s':.00006}
(ROOT/'data'/'R21_CERTIFIED_FORMULAS.json').write_text(json.dumps(res,indent=2))
print('figures+photo-index+engineering-netlists completed',json.dumps(res))
