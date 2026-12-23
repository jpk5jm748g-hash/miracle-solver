#!/usr/bin/env python3
"""Model-reference measurement apparatus figures (NOT measurements of a superconductor)."""
from pathlib import Path
import math, csv, json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyBboxPatch, FancyArrowPatch, Arc
from matplotlib.lines import Line2D
from scipy.constants import mu_0
from PIL import Image
ROOT=Path(__file__).resolve().parent.parent
F=ROOT/'figures'; F.mkdir(exist_ok=True)
R=ROOT/'results'; R.mkdir(exist_ok=True)
D=ROOT/'docs'; D.mkdir(exist_ok=True)
A=ROOT/'assets'; A.mkdir(exist_ok=True)
PLT={'ink':'#172539','muted':'#61748b','copper':'#986b35','teal':'#167e87','gold':'#b18c35','red':'#b44239','blue':'#305e9e','gray':'#e9edf1'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.titlesize':13,'axes.labelsize':9})
def block(ax,xy,wh,label,fc='#f6f8fa',ec='#172539',fontsize=9):
 x,y=xy;w,h=wh
 p=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.03,rounding_size=.08',linewidth=1.7,edgecolor=ec,facecolor=fc)
 ax.add_patch(p);ax.text(x+w/2,y+h/2,label,ha='center',va='center',fontsize=fontsize,color=PLT['ink'],linespacing=1.6);return p
def arrow(ax,a,b,c='#355778',lw=1.8,style='-|>',ls='solid'):
 ax.add_patch(FancyArrowPatch(a,b,arrowstyle=style,mutation_scale=12,linewidth=lw,color=c,linestyle=ls))
def setup_ax(title,lim=(0,14,0,7)):
 fig,ax=plt.subplots(figsize=(12.4,5.8),dpi=150)
 ax.set(xlim=lim[:2],ylim=lim[2:]);ax.set_aspect('equal');ax.axis('off');ax.text(lim[0],lim[3]-.14,title,fontsize=15,fontweight='bold',color=PLT['ink'],va='top');return fig,ax
def save(fig,n):
 fig.savefig(F/(n+'.pdf'),bbox_inches='tight',pad_inches=.15)
 fig.savefig(F/(n+'.png'),bbox_inches='tight',pad_inches=.15,dpi=220)
 plt.close(fig)
# Figure 1: hardware station, 3 separate electrical domains
fig,ax=setup_ax('Independent force / sense, magnetic field and thermal loops')
block(ax,(.35,4.2),(2.7,1.25),'Keithley 6221\ncurrent source\ncurrent reversal',fc='#e5ecf4')
block(ax,(.35,1.95),(2.7,1.25),'Keithley 2182A\nnanovoltmeter\nhigh-Z differential',fc='#e5ecf4')
block(ax,(5.1,3.05),(3.3,2.0),'Four isolated contact pads\nI+  V+  V-  I-\nUNPOPULATED SAMPLE SLOT',fc='#f8f5e7',ec=PLT['gold'])
# sense and force independent
ax.plot([3.05,4.5,4.5,5.1],[4.8,4.8,4.35,4.35],color=PLT['red'],lw=2)
ax.plot([3.05,4.0,4.0,5.1],[4.4,4.4,3.93,3.93],color=PLT['red'],lw=2)
ax.plot([3.05,4.75,4.75,5.1],[2.85,2.85,3.64,3.64],color=PLT['blue'],lw=2)
ax.plot([3.05,4.2,4.2,5.1],[2.25,2.25,3.32,3.32],color=PLT['blue'],lw=2)
ax.text(3.4,5.06,'force (2 leads)',color=PLT['red'],fontsize=8)
ax.text(3.45,1.75,'sense (2 separate leads)',color=PLT['blue'],fontsize=8)
# synchronized trigger+RS232
ax.annotate('',xy=(.4,3.21),xytext=(.4,4.18),arrowprops=dict(arrowstyle='<->',lw=1.8,color=PLT['muted'],linestyle='dotted'))
ax.text(.56,3.72,'RS-232 + Trigger Link',color=PLT['muted'],rotation=90,fontsize=7,va='center')
block(ax,(10.0,5.3),(3.5,1.0),'Isolated coil driver\nseries-connected copper coils',fc='#f7eee6')
block(ax,(10.0,3.25),(3.5,1.0),'Two 100-turn normal-copper coils\nshared series current',fc='#fff6e9')
ax.annotate('',xy=(11.75,4.25),xytext=(11.75,5.3),arrowprops=dict(arrowstyle='<->',lw=1.8,color=PLT['copper']))
arrow(ax,(10.0,3.75),(8.45,4.6),c=PLT['copper'],ls='dashed',style='-|>')
ax.text(8.8,4.65,'B field\n(no galvanic connection)',color=PLT['copper'],fontsize=7)
block(ax,(10,1.05),(3.5,1.0),'Lake Shore 336: PT100 / heater\nindependent thermal control',fc='#eaf3ed')
arrow(ax,(10,1.53),(7.75,3.03),c=PLT['teal'],ls='dashed')
block(ax,(5.1,.75),(3.3,1.0),'Lake Shore 475 Hall probe\nB-field readback / calibration',fc='#e3f3f5')
arrow(ax,(8.4,1.3),(10,3.25),c=PLT['teal'],ls='dashed')
ax.text(7.05,.22,'No sample, measured superconducting signal or coil assembly is asserted.',ha='center',fontsize=8,color=PLT['muted'])
save(fig,'r29_station_architecture')
# Figure 2: galvanic netlist four probe, deliberately no pad-to-pad copper
fig,ax=setup_ax('Four-terminal Kelvin scheme: independent wires, empty specimen position',lim=(0,14,0,7.0))
block(ax,(.3,3.3),(2.25,1.25),'6221 current source\nFORCE HI / LO',fc='#e5ecf4')
block(ax,(11.2,2.65),(2.45,1.25),'2182A voltmeter\nSENSE HI / LO',fc='#e5ecf4')
ax.add_patch(Rectangle((4.65,2.45),5.05,2.20,facecolor='#f4f6f8',edgecolor='#637283',lw=1.3))
ax.text(7.17,4.43,'INSULATED FOUR-PAD CARRIER',ha='center',fontsize=10,fontweight='bold',color=PLT['ink'])
xs=[5.2,6.5,7.75,9.05]
for x,name,c in zip(xs,['I+','V+','V-','I-'],[PLT['red'],PLT['blue'],PLT['blue'],PLT['red']]):
 ax.add_patch(Rectangle((x-.17,3.22),.34,.44,fc='#d6b14a',ec='#806b25'))
 ax.text(x,3.86,name,ha='center',color=c,fontweight='bold')
ax.add_patch(Rectangle((6.90,2.83),.48,.68,edgecolor=PLT['red'],facecolor='white',linestyle='dashed',lw=1.4))
ax.text(7.14,2.60,'SAMPLE ABSENT',ha='center',fontsize=7.5,color=PLT['red'])
# four distinct electrical nets, no galvanic short at unpopulated slot
# Source lead goes to I+ directly from the left
ax.plot([2.55,4.35,4.35,5.2],[4.19,4.19,3.44,3.44],lw=2.5,color=PLT['red'])
# Current return traverses a route above all pads, to I- only
ax.plot([2.55,3.36,3.36,10.32,10.32,9.05],[3.64,3.64,5.38,5.38,3.44,3.44],lw=2.4,color=PLT['red'])
# sense HI connects to V+ from the right, over bottom track
ax.plot([11.2,10.68,10.68,6.5],[3.58,3.58,2.13,2.13],lw=2.4,color=PLT['blue'])
ax.plot([6.5,6.5],[2.13,3.44],lw=2.4,color=PLT['blue'])
# sense LO connects to V- from the right via lane y=1.15, avoiding gold pad stubs
ax.plot([11.2,11.0,11.0,7.75,7.75],[2.97,2.97,1.30,1.30,3.44],lw=2.4,color=PLT['blue'])
ax.text(7.1,.70,'Four independent nets. No copper path between any sample contacts in the empty fixture.',ha='center',fontsize=8,color=PLT['muted'])
ax.text(7.1,.34,'Current-reversal Delta resistance: R = [V(+I,-dt) - 2 V(-I,0) + V(+I,+dt)]/(4 I)',ha='center',fontsize=8.5,color=PLT['ink'])
save(fig,'r29_kelvin_four_probe')
# Figure 3: carrier routing (all pads isolated) and dimensions
fig,ax=setup_ax('40 x 25 mm vacant ceramic carrier / conceptual contact geometry',lim=(0,14,0,8.1))
ax.add_patch(Rectangle((1.5,1.5),10,5.5,facecolor='#f6f0de',edgecolor=PLT['ink'],linewidth=1.6))
# sample recess x center4.85->8.15 y3.4-5.1
ax.add_patch(Rectangle((4.85,3.35),3.3,1.65,facecolor='white',edgecolor='#87939c',lw=1.3,linestyle='dashed'))
ax.text(6.5,4.58,'VACANT DUT AREA',ha='center',fontsize=9,fontweight='bold',color=PLT['red'])
# pad coordinates outside / on slot sides without any bridging traces
contacts=[('I+',5.25,3.45,PLT['red']),('V+',6.0,3.45,PLT['blue']),('V-',7.0,3.45,PLT['blue']),('I-',7.75,3.45,PLT['red'])]
for name,x,y,c in contacts:
 ax.add_patch(Rectangle((x-.17,y-.12),.34,.34,facecolor='#d6b14a',edgecolor='#806b25',lw=1))
 ax.text(x,3.88,name,fontsize=9,ha='center',color=c,fontweight='bold')
# distinct traces with no contact near slot
routes=[[(5.25,3.43),(4.42,3.43),(4.42,6.35),(2.1,6.35)],
        [(6.0,3.43),(5.65,2.78),(3.18,2.78),(3.18,1.97),(2.1,1.97)],
        [(7,3.43),(7.35,2.35),(10.75,2.35)],
        [(7.75,3.43),(8.7,3.43),(8.7,6.35),(10.75,6.35)]]
for points,c in zip(routes,[PLT['red'],PLT['blue'],PLT['blue'],PLT['red']]):
 ax.plot([p[0] for p in points],[p[1] for p in points],color=c,lw=3,solid_capstyle='round')
for n,(x,y) in enumerate([(2.1,6.35),(2.1,1.97),(10.75,2.35),(10.75,6.35)]):
 ax.add_patch(Circle((x,y),.095,facecolor='#c1a85e',edgecolor=PLT['ink']))
ax.annotate('',xy=(1.5,1.1),xytext=(11.5,1.1),arrowprops=dict(arrowstyle='<->'))
ax.text(6.5,.93,'40 mm board envelope',ha='center',fontsize=9)
ax.annotate('',xy=(11.95,1.5),xytext=(11.95,7),arrowprops=dict(arrowstyle='<->'))
ax.text(12.15,4.3,'25 mm',rotation=90,ha='center')
ax.text(6.5,7.42,'Reference pad layout: dimensions other than board envelope require specimen approval.',ha='center',color=PLT['muted'],fontsize=8)
save(fig,'r29_carrier_isolation')
# Figure 4: optional two copper layer exchange network
fig,ax=setup_ax('Two-channel permutation network / two insulated layers',lim=(0,14,0,6.5))
block(ax,(.6,3.6),(2.0,.8),'A IN',fc='#e7eff7');block(ax,(.6,1.5),(2.0,.8),'B IN',fc='#fff0e4')
block(ax,(11.5,3.6),(2.0,.8),'A OUT',fc='#fff0e4');block(ax,(11.5,1.5),(2.0,.8),'B OUT',fc='#e7eff7')
# crossing with no galvanic node. Use rounded layered traces with apparent gap at crossing
ax.plot([2.6,5.8,7.95,11.5],[4,4,1.9,1.9],lw=5,color=PLT['blue'],solid_capstyle='round')
ax.plot([2.6,5.6,8.1,11.5],[1.9,1.9,4,4],lw=5,color=PLT['copper'],solid_capstyle='round')
ax.text(4.05,4.35,'L1 copper: A to B',ha='center',color=PLT['blue'])
ax.text(4.2,1.42,'L2 copper: B to A',ha='center',color=PLT['copper'])
ax.add_patch(Circle((6.87,2.95),.35,edgecolor=PLT['ink'],facecolor='white',linewidth=1.2))
ax.text(6.87,2.95,'NO\nVIA',ha='center',va='center',fontsize=6.5,color=PLT['red'])
ax.text(7,5.5,'Port map: A_IN -> B_OUT,  B_IN -> A_OUT',ha='center',fontweight='bold',fontsize=11)
ax.text(7,.7,'No metallic junction at crossing; an external channel exchange is NOT a microscopic pi Josephson junction.',ha='center',fontsize=8,color=PLT['muted'])
save(fig,'r29_swap_coupler')
# Figure 5: exact helmholtz coil cross-section and field uniformity along axis
N=100;RR=.04;I=.5; d=RR
z=np.linspace(-.02,.02,501)
def Baxis(zz):
 return mu_0*N*I*RR**2/2*((RR**2+(zz-RR/2)**2)**(-1.5)+(RR**2+(zz+RR/2)**2)**(-1.5))
B0=float(Baxis(0))
fig,axes=plt.subplots(1,2,figsize=(11.5,4.65),dpi=170)
ax=axes[0];ax.set_title('Helmholtz geometry (side cross-section)')
for x in [-RR/2,RR/2]:
 ax.plot([x*1000,x*1000],[-RR*1000,RR*1000],color=PLT['copper'],lw=5)
ax.scatter([0],[0],marker='x',s=65,color=PLT['red'],label='sample centre (no DUT)')
ax.annotate('',xy=(-20,-48),xytext=(20,-48),arrowprops=dict(arrowstyle='<->',color=PLT['ink']))
ax.text(0,-51,'separation = 40 mm',ha='center',fontsize=8)
ax.set(xlabel='coil axial position (mm)',ylabel='radius (mm)',xlim=(-30,30),ylim=(-54,48));ax.set_aspect('equal');ax.grid(alpha=.14)
ax=axes[1];ax.plot(z*1000,Baxis(z)/B0-1,lw=2.4,label='exact ideal axial field')
ax.axvspan(-5,5,alpha=.12,color=PLT['teal'],label='sample ROI +/-5 mm')
ax.set(xlabel='axial offset z (mm)',ylabel='relative axial field B(z)/B0 - 1',title='Field homogeneity at 0.5 A');ax.grid(alpha=.25)
ax.legend(loc='lower right',fontsize=7)
fig.suptitle(f'Two normal-copper coils, N={N}/coil, R=d={RR*1000:.0f} mm: B(0) = {B0*1e3:.6f} mT',y=1.02,fontweight='bold')
fig.tight_layout();save(fig,'r29_helmholtz_analytic')
# Figure 6: independent Biot Savart real-space coil quadrature and field uniformity transverse/axial
# c.f. r=(x,y,z) where circle in xy, coils at z+-d/2
angles=np.linspace(0,2*np.pi,4096,endpoint=False);dc=2*np.pi/4096
xring=RR*np.cos(angles); yring=RR*np.sin(angles)
dlx=-RR*np.sin(angles)*dc; dly=RR*np.cos(angles)*dc
MU=mu_0/(4*np.pi)*N*I
def bfield(x,y,z):
 sx=sy=sz=0.0
 for zc in (-d/2,d/2):
  dx=x-xring;dy=y-yring;dz=z-zc
  inv=(dx*dx+dy*dy+dz*dz)**(-1.5)
  sx+=np.sum(dly*dz*inv)
  sy+=np.sum(-dlx*dz*inv)
  sz+=np.sum((dlx*dy-dly*dx)*inv)
 return MU*np.array([sx,sy,sz])
# R^2+/-; other stats sample cylinder radius<=5mm, |z|<=5mm
rows=[]; mdev=0
for rr in np.linspace(0,.005,11):
 for zz in np.linspace(-.005,.005,21):
  b=bfield(rr,0,zz)
  rel=abs(b[2]-B0)/B0
  rows.append({'radial_mm':float(rr*1000),'axial_mm':float(zz*1000),'Bz_mT':float(b[2]*1e3),'transverse_mT':float(np.linalg.norm(b[:2])*1e3),'rel_axial_error':float(rel)})
  mdev=max(mdev,rel)
with open(R/'r29_coil_roi.csv','w',newline='') as fo:
 w=csv.DictWriter(fo,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# quantify actual coil wire, user illustrative R/m
wirelen=2*N*2*np.pi*RR
res=wirelen*0.0535
power=I*I*res
out={'coil':{'radius_m':RR,'coil_spacing_m':d,'turns_per_coil':N,'current_A':I,'ideal_B_center_T':B0,'copper_length_m':wirelen,'AWG22_assumed_ohm_per_m':.0535,'nominal_series_resistance_ohm':res,'nominal_voltage_V':I*res,'nominal_power_W':power,'roi_max_Bz_rel_deviation_quadrature':mdev,'sample_ROI_radius_mm':5,'sample_ROI_halfheight_mm':5,'quadrature_segments_per_turn':4096},'delta':{'3_sample_weights':[1,-2,1],'thermal_quadratic_drift_bias_coefficient_tau2_per_2I':.5,'independent_noise_std_factor':math.sqrt(6)/4}}
(R/'R29_ENGINEERING_CHECKS.json').write_text(json.dumps(out,indent=2))
fig,ax=plt.subplots(figsize=(8,4.35),dpi=150)
p=np.array(rows);a=np.array([r['radial_mm'] for r in rows]);b=np.array([r['axial_mm'] for r in rows]);q=np.array([r['rel_axial_error']*100 for r in rows]);
sc=ax.scatter(b,a,c=q,cmap='viridis',s=36,vmin=0,vmax=max(q)*1.02)
fig.colorbar(sc,ax=ax,label='Absolute axial-field deviation (%)')
ax.set(xlabel='axial position (mm)',ylabel='radial offset (mm)',title='Ideal filament coil: centre +/-5 mm, radius <=5 mm')
fig.tight_layout();save(fig,'r29_roi_biot_savart')
# Figure7: exactly cancel constant linear thermal; polynomial/drift model, labels as simulation
th=np.linspace(-.15,.15,101)
Itest=1e-5;Rs=0.5;emf0=2e-6;slope=.3e-6 # V/s
quad=.04e-6 # V/s^2
# use dt .05 for 3 samples; bias bdt²/2I =5e-6 Ohm? actual .04e-6*0.0025/(2e-5)=5e-6 ohms
h=.05
Vminus=Itest*Rs+emf0-slope*h+quad*h*h
Vzero=-Itest*Rs+emf0
Vplus=Itest*Rs+emf0+slope*h+quad*h*h
est=(Vminus-2*Vzero+Vplus)/(4*Itest)
fig,ax=plt.subplots(figsize=(9,4.1),dpi=170)
for y,t,color in [(Vminus,-h,PLT['blue']),(Vzero,0,PLT['red']),(Vplus,h,PLT['blue'])]:ax.scatter([t],[y*1e6],color=color,s=55,zorder=5)
ax.plot(th,(emf0+slope*th+quad*th*th+Itest*Rs)*1e6,linestyle='--',color=PLT['blue'],label='+I branch')
ax.plot(th,(emf0+slope*th+quad*th*th-Itest*Rs)*1e6,linestyle='--',color=PLT['red'],label='-I branch')
ax.set(title=f'Illustrative synthetic Delta sequence (R=0.5 ohm; recovered {est:.9f} ohm)',xlabel='relative time (s)',ylabel='voltage (microvolt)');ax.grid(alpha=.22);ax.legend(fontsize=8)
ax.text(.02,.13,'Analytic calibration signal ONLY\nNOT a sample measurement',transform=ax.transAxes,color=PLT['muted'],fontsize=9)
fig.tight_layout();save(fig,'r29_delta_calibration')
# Crop only prior CONCEPT render's central fixture: avoid inaccurate coil power wiring and labels.
input_render=Path('/mnt/data/wide_clean_high_resolution_studio_style_conceptu.png')
if input_render.exists():
 im=Image.open(input_render)
 # Central mechanical close-up: avoid the left/right mock power blocks and most overlay text
 im=im.crop((400,260,1280,660))
 im.save(F/'r29_empty_fixture_CGI_CROP.png')
# Verified external actual-manufacturer photography is linked, not copied into released paper
sources=[
 ('Keithley 6221', 'current source', 'https://www.tek.com/en/products/keithley/low-level-sensitive-and-specialty-instruments/series-6200'),
 ('Keithley 2182A', 'nanovoltmeter', 'https://www.tek.com/en/products/keithley/low-level-sensitive-and-specialty-instruments/nanovoltmeter-model-2182a'),
 ('Lake Shore 475', 'gaussmeter', 'https://www.lakeshore.com/products/categories/overview/magnetic-products/gaussmeters-teslameters/model-475-dsp-gaussmeter'),
 ('Lake Shore 336', 'PT100 temperature controller', 'https://www.lakeshore.com/products/categories/overview/temperature-products/cryogenic-temperature-controllers/model-336-cryogenic-temperature-controller'),
]
with open(D/'GENUINE_COMPONENT_PHOTO_LINKS.csv','w',newline='') as fo:
 w=csv.writer(fo);w.writerow(['exact_product','function','official_manufacturer_page_with_actual_photograph']);w.writerows(sources)
with open(D/'MEASUREMENT_NETLIST.csv','w',newline='') as fo:
 w=csv.writer(fo);w.writerow(['from_instrument_port','net','DUT_contact','purpose','rule']);
 w.writerows([
 ['6221 SOURCE HI','FORCE_HI','I+','applied +I/-I','independent from V+'],
 ['6221 SOURCE LO','FORCE_LO','I-','current return','independent from V-'],
 ['2182A INPUT HI','SENSE_HI','V+','differential voltage positive','no force current through sense lead'],
 ['2182A INPUT LO','SENSE_LO','V-','differential voltage negative','no force current through sense lead'],
 ['6221 RS232','RS232','2182A RS232','Delta synchronization','not connected to DUT'],
 ['6221 Trigger Link','TRIGGER_LINK','2182A Trigger Link','Delta trigger','not connected to DUT'],
 ['independent coil driver +','COIL_SERIES','coil A+, coil A-, coil B+, coil B-','A minus connected to B plus','copper coil only'],
 ['Lake Shore 336 RTD+/- 4 leads','RTD4','PT100 sensor','temperature sensor readout','electrically isolated from specimen'],
 ['Lake Shore 336 heater+/-','HEATER','carrier heater','temperature actuation','separate heater control and interlock'],
 ['Lake Shore 475 probe','HALL','calibrated probe','actual B field','not electrically connected to specimen']])
print(json.dumps(out,indent=2))
