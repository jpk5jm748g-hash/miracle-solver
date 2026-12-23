"""Draw candidate device before any V10 simulation. Dimensions in um; not tape-out."""
from pathlib import Path
import json, numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Wedge, FancyBboxPatch
from matplotlib.backends.backend_pdf import PdfPages
import ezdxf
ROOT=Path(__file__).resolve().parents[1]; d=json.loads((ROOT/'data/design_v10.json').read_text()); p=d['geometry_um']; R=p['ring_radius']; w=p['ring_width']; sep=2*R+w+p['ring_gap']; x0=sep/2
out=ROOT/'figures'; out.mkdir(exist_ok=True)
figs=[]
# 1: scaled geometry
fig,ax=plt.subplots(figsize=(8.27,11.69)); ax.set_aspect('equal'); ax.set_xlim(-28,28); ax.set_ylim(-17,17)
for i,x in enumerate([-x0,x0]):
    ax.add_patch(Wedge((x,0),R+w/2,0,360,width=w,color='#147d93',alpha=.85,label='LN core' if i==0 else None))
    ax.add_patch(Wedge((x,0),R+.6,0,360,width=1.2,fill=False,ls='--',lw=1.2,edgecolor='#b97718',label='Top RF electrode projected' if i==0 else None))
    ax.plot([x,x],[0,9.4],ls=':',c='grey'); ax.text(x,0.6,('Ring A: +Ez' if i==0 else 'Ring B: -Ez'),ha='center',fontsize=9)
    side=-1 if i==0 else 1; ax.add_patch(Rectangle((x+side*R-(2 if i==0 else 0),-.6),2,1.2,color='#b97718',alpha=.65)); ax.text(x+side*14,2.2,'RF lead',ha='center',fontsize=8)
ybus=-(R+w/2+p['bus_gap']+p['bus_width']/2); ax.add_patch(Rectangle((-27,ybus-.5),54,1,color='#147d93',alpha=.6)); ax.text(-26,ybus-1.8,'Pump / optical bus',fontsize=9)
ax.annotate(f"{p['ring_gap']:.2f} um optical gap (screening)",xy=(0,0),xytext=(0,14),ha='center',arrowprops=dict(arrowstyle='->'),fontsize=9)
ax.annotate('0.3 um bus gap',xy=(-x0,-10.65),xytext=(-25,-15.7),arrowprops=dict(arrowstyle='->'),fontsize=8)
ax.set_xlabel('x (um)'); ax.set_ylabel('y (um)'); ax.set_title('V10-R2 | two-ring EO photonic molecule\nTop view: optical and electrode intent, to scale'); ax.legend(loc='upper right',fontsize=7); ax.grid(alpha=.18)
fig.tight_layout(); figs.append(fig); fig.savefig(out/'device_top_v10.svg')
# 2: cross section and differential RF equivalent
fig,axs=plt.subplots(2,1,figsize=(8.27,11.69),gridspec_kw={'height_ratios':[1,1.3]}); ax=axs[0]; ax.set_aspect('equal'); ax.set_xlim(-1.7,1.7); ax.set_ylim(-1.5,1.6)
ax.add_patch(Rectangle((-1.65,-1.45),3.3,.5,color='#b7c5d3')); ax.add_patch(Rectangle((-1.65,-.95),3.3,1.9,color='#e9e2d0')); ax.add_patch(Rectangle((-.5,-.3),1,.6,color='#147d93'))
for y in [-1,.9]:ax.add_patch(Rectangle((-.6,y),1.2,.1,color='#b97718'))
ax.annotate('',xy=(0,.2),xytext=(0,-.2),arrowprops=dict(arrowstyle='->',color='white',lw=2));ax.text(0,.02,'LN',ha='center',color='white',fontsize=8)
for a,b,x,txt in [(-.3,.3,.8,'0.6 LN'),(.3,.9,1.05,'0.6 oxide'),(-.9,-.3,1.05,'0.6 oxide')]:
 ax.annotate('',xy=(x,a),xytext=(x,b),arrowprops=dict(arrowstyle='<->'));ax.text(x+.08,(a+b)/2,txt,va='center',fontsize=8)
ax.text(-1.58,-1.22,'Si handle (truncated)',fontsize=8);ax.text(-1.58,.98,'NbTiN, 0.1 um nominal',fontsize=8); ax.set_title('Cross-section through either ring | dimensions in um'); ax.set_xlabel('radial offset');ax.set_ylabel('z')
ax=axs[1];ax.set_xlim(0,12);ax.set_ylim(0,9);ax.axis('off');ax.set_title('RF and optical control wiring | functional netlist')
def box(x,y,w,h,t):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.08',facecolor='#f0f4f6',edgecolor='#385065'));ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=9)
def arrow(x,y,X,Y):ax.annotate('',(X,Y),(x,y),arrowprops=dict(arrowstyle='->',lw=1.4,color='#385065'))
box(.3,6.6,2.3,1,'50 ohm input\n5 GHz');box(3.1,6.6,2.3,1,'Coupling C /\ninductive tap');box(6,6.3,2.4,1.6,'Superconducting L\nC_A + C_B + Cpar');box(9.1,6.6,2.4,1,'DC trim +\nRF bias tee');arrow(2.6,7.1,3.1,7.1);arrow(5.4,7.1,6,7.1);arrow(9.1,7.1,8.4,7.1)
box(3.2,3.8,2.4,1.3,'Ring A\nVtop - Vbottom = +V');box(6.6,3.8,2.4,1.3,'Ring B\nVtop - Vbottom = -V');arrow(6.7,6.3,4.4,5.1);arrow(7.6,6.3,7.8,5.1);arrow(5.6,4.45,6.6,4.45)
box(.3,1.1,2.4,1.2,'1550 nm pump\nphase / frequency lock');box(4,1.1,3.8,1.2,'Optical doublet\nseparation = 5 GHz target');box(9.2,1.1,2.4,1.2,'Signal filter +\noptical collection');arrow(2.7,1.7,4,1.7);arrow(7.8,1.7,9.2,1.7);arrow(4.4,3.8,5.2,2.3);arrow(7.8,3.8,6.6,2.3)
ax.text(6,.25,'Separate DC trims and crossover/via routing outside optical keepouts. No mask release.',ha='center',fontsize=8)
fig.tight_layout();figs.append(fig);fig.savefig(out/'device_cross_v10.svg')
# 3: System / thermal boundary
fig,ax=plt.subplots(figsize=(8.27,11.69));ax.set_xlim(0,12);ax.set_ylim(0,8);ax.axis('off');ax.set_title('V10-R2 | cryogenic system and acceptance planes')
box(.3,5.8,2.4,1,'Microwave qubit\n50 ohm line');box(.3,3.5,2.4,1,'Laser + EOM\npump attenuator');box(4.1,4.5,3.8,1.5,'20 mK cold stage\nEO die + filter + RF LC');box(9.2,4.7,2.4,1.1,'Fiber output\nquantum receiver');arrow(2.7,6.3,4.1,5.5);arrow(2.7,4,4.1,5.0);arrow(7.9,5.25,9.2,5.25)
box(4.1,2.6,3.8,1,'LN/oxide conduction\nK(T) = k0 T^3');box(4.1,.8,3.8,1,'Kapitza interface\nT0 = 20 mK reservoir');arrow(6,4.5,6,3.6);arrow(6,2.6,6,1.8)
ax.text(6,7.1,'Reference planes: chip ports (internal) and system connectors (end-to-end)',ha='center',fontsize=9);ax.text(6,.2,'Thermal design values are assumptions; validate patterned-film properties before release.',ha='center',fontsize=8)
fig.tight_layout();figs.append(fig)
with PdfPages(out/'device_blueprint_v10.pdf') as pdf:
 for fig in figs:pdf.savefig(fig)
for fig in figs:plt.close(fig)
# Editable DXF: schematic geometry, not process-layer-qualified mask.
doc=ezdxf.new();doc.units=13 # micrometers
for name,c in [('LN_CORE',4),('TOP_RF',2),('BOTTOM_RF',6),('OPT_BUS',5),('DIE_BOUNDARY',8)]: doc.layers.new(name,dxfattribs={'color':c})
m=doc.modelspace();
for x in [-x0,x0]:
 for layer,rr in [('LN_CORE',w),('TOP_RF',1.2),('BOTTOM_RF',1.2)]:
  for rad in [R-rr/2,R+rr/2]:m.add_circle((x,0),rad,dxfattribs={'layer':layer})
m.add_lwpolyline([(-27,ybus-.5),(27,ybus-.5),(27,ybus+.5),(-27,ybus+.5)],close=True,dxfattribs={'layer':'OPT_BUS'});m.add_lwpolyline([(-1000,-1000),(1000,-1000),(1000,1000),(-1000,1000)],close=True,dxfattribs={'layer':'DIE_BOUNDARY'});doc.saveas(out/'device_layout_v10.dxf')
print('Blueprint created before simulation:',out/'device_blueprint_v10.pdf')
