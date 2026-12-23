"""Generate dimensioned engineering artwork + assembly GDSII; no process-deck signoff."""
from pathlib import Path
import json, math, struct, datetime
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Polygon as MP, Rectangle, Circle, FancyArrowPatch
from shapely.geometry import box, LineString, Point, Polygon
from shapely.affinity import rotate
from shapely.ops import unary_union
P=Path(__file__).resolve().parent
D=json.loads((P/'design.json').read_text())
ROT=45
# crystal coordinate system (a,c); coupon coordinate system (X,Y), positive CCW rotation.
def tr(p): x,y=p; a=math.radians(ROT); return (x*math.cos(a)-y*math.sin(a),x*math.sin(a)+y*math.cos(a))
def local_rect(x0,y0,x1,y1):return rotate(box(x0,y0,x1,y1),ROT,origin=(0,0))
def lead(points,w):return LineString(points).buffer(w/2,cap_style=2,join_style=2)
body=box(-2000,-1000,2000,1000); gauge=box(-500,-1000,500,1000)
flake=local_rect(-30,-10,30,10); graphite=local_rect(-35,-12,35,12); hbn=local_rect(-41,-17,41,17); cap=local_rect(-32,-12,32,12)
windows=[local_rect(x-2.5,-11,x+2.5,11) for x in [-25,-10,10,25]]
roi=Point(0,0).buffer(4,resolution=32)
nets={}
# Contacts and routes: local stripes reach +/-80 before fanning out in coupon coordinates.
for n,x,sgn,path,pad in [
 ('I+',-25,1,[(-300,-200),(-1000,-650),(-1400,-650)],(-1400,-650)),
 ('V+',-10,-1,[(300,-400),(1000,-650),(1400,-650)],(1400,-650)),
 ('V-',10,1,[(-300,400),(-1000,650),(-1400,650)],(-1400,650)),
 ('I-',25,-1,[(350,-60),(1000,0),(1400,0)],(1400,0))]:
 p0=tr((x,0)); p1=tr((x,sgn*80)); pp=tr((x,sgn*8))
 # stripe extends 9 um to opposite side of centre for sufficient overlap.
 stripe=local_rect(x-1.5,-9,x+1.5,9)
 a=unary_union([stripe,lead([pp,p1],3),lead([tr((x,sgn*79))]+path,8),box(pad[0]-150,pad[1]-150,pad[0]+150,pad[1]+150)])
 assert a.is_valid and a.geom_type=='Polygon' and a.intersection(flake).area>45
 nets[n]=a
pad=(1400,650)
gate=unary_union([lead([tr((33,0)),tr((90,0)),(300,400),(1000,650),pad],8),box(1250,500,1550,800)])
assert gate.is_valid and gate.geom_type=='Polygon' and gate.intersection(graphite).area>0
allnets={**nets,'GATE':gate}; minsep=min(a.distance(b) for i,a in enumerate(allnets.values()) for b in list(allnets.values())[i+1:]);assert minsep>1
assert all(body.covers(v) for v in allnets.values()); assert all(roi.distance(v)>0 for v in allnets.values()); assert hbn.covers(graphite)
assert all(w.difference(cap).area<1e-8 for w in windows)
assert all(a.intersection(flake).difference(w).area<1e-8 for a,w in zip(nets.values(),windows))
# All shapes are positive polygons; cap has separate opening layer.
shapes=[(1,'COUPON',body),(2,'GAUGE_REFERENCE',gauge),(10,'GATE_METAL',gate),(11,'GRAPHITE_TRANSFER',graphite),(12,'BOTTOM_HBN_TRANSFER',hbn),(13,'TA2NISE5_TRANSFER',flake),(14,'TOP_HBN_TRANSFER',cap)]+[(15,'CONTACT_WINDOW',w) for w in windows]+[(20,n,a) for n,a in nets.items()]+[(30,'OPTICAL_ROI',roi)]
for layer,name,shape in shapes: assert shape.geom_type=='Polygon' and not shape.interiors
# Exact source data in micrometres; GDS coordinates quantized to 1 nm.
layout={'units':'um','origin':'active region center','rotation_crystal_to_coupon_deg':45,'layers':[{'layer':l,'name':n,'vertices_um':[[round(x,6),round(y,6)] for x,y in p.exterior.coords]} for l,n,p in shapes], 'geometric_checks':{'minimum_net_separation_um':minsep,'roi_clear':True,'bottom_hbn_contains_gate':True,'contact_overlap_and_window':True,'rule':'analytical geometry only; no foundry process rules'}}
(P/'layout.json').write_text(json.dumps(layout,indent=2)+'\n')
# SVG layer artwork, not a photograph.
colors={1:'#d9dfe8',2:'#e1edf4',10:'#b88928',11:'#505766',12:'#85b9a3',13:'#648bb7',14:'#9bcabc',15:'#ffffff',20:'#bd8d38',30:'#bc5247'}
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="4mm" height="2mm" viewBox="-2000 -1000 4000 2000">','<g transform="scale(1,-1)">']
for l,n,p in shapes:
 pts=' '.join(f'{x:.6f},{y:.6f}' for x,y in p.exterior.coords);svg.append(f'<polygon id="L{l}_{n.replace("+","p").replace("-","m")}_{len(svg)}" points="{pts}" fill="{colors[l]}" stroke="none" opacity="{.4 if l in (2,12,14) else 1}"/>')
svg+=['</g>','</svg>'];(P/'layout.svg').write_text('\n'.join(svg))
# Minimal standard GDSII stream: user unit 1 um, database unit 1 nm. Assembly and reference layers are not all lithography masks.
def rec(t,d,b=b''):return struct.pack('>HBB',4+len(b),t,d)+b
def ints(vals):return struct.pack('>'+'h'*len(vals),*vals)
def asc(s):b=s.encode('ascii');return b+(b'\x00' if len(b)%2 else b'')
def real8(v):
 if v==0:return b'\0'*8
 sign=0x80 if v<0 else 0;v=abs(v);e=64
 while v>=1:v/=16;e+=1
 while v<1/16:v*=16;e-=1
 mant=int(round(v*(1<<56)))
 if mant==(1<<56):mant//=16;e+=1
 return bytes([sign|e])+mant.to_bytes(7,'big')
stamp=ints([2026,12,3,17,19,0]*2)
gds=rec(0,2,ints([600]))+rec(1,2,stamp)+rec(2,6,asc('EI_DUAL_R10'))+rec(3,5,real8(0.001)+real8(1e-9))+rec(5,2,stamp)+rec(6,6,asc('EI_DUAL_R10'))
for l,n,p in shapes:
 xy=[(round(x*1000),round(y*1000)) for x,y in p.exterior.coords];assert xy[0]==xy[-1];assert len(xy)<8191
 gds+=rec(8,0)+rec(13,2,ints([l]))+rec(14,2,ints([0]))+rec(16,3,struct.pack('>'+'i'*(2*len(xy)),*[c for pair in xy for c in pair]))+rec(17,0)
gds+=rec(7,0)+rec(4,0);(P/'layout.gds').write_bytes(gds)
# Recheck the quantized geometry before reporting GDS validity. The layout is not a foundry DRC.
rounded={n:Polygon([(round(x*1000)/1000,round(y*1000)/1000) for x,y in p.exterior.coords]) for n,p in allnets.items()}
assert all(p.is_valid for p in rounded.values())
qsep=min(a.distance(b) for i,a in enumerate(rounded.values()) for b in list(rounded.values())[i+1:])
assert qsep>6.49
# Parse generated stream record lengths and boundary count.
pos=0;counts={}
while pos<len(gds):
 size,t,d=struct.unpack('>HBB',gds[pos:pos+4]);assert size>=4 and size%2==0 and pos+size<=len(gds);counts[t]=counts.get(t,0)+1;pos+=size
assert pos==len(gds) and counts[8]==len(shapes) and counts[16]==len(shapes)
# Drawing style; vector PDF. All page captions identify nominal dimensions.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.titlesize':11})
navy='#18354e'; gray='#526878'; amber='#ad7b2a'; blue='#46769d'; green='#59977f'
def draw(ax,p,col,alpha=1,edge=None):
 ax.add_patch(MP(list(p.exterior.coords),closed=True,facecolor=col,edgecolor=edge or col,alpha=alpha,lw=.65))
def frame(fig,number,title,sub):
 fig.text(.075,.956,'EI-DUAL  /  R10',fontsize=10,fontweight='bold',color=blue);fig.text(.075,.922,title,fontsize=17,fontweight='bold',color=navy);fig.text(.075,.892,sub,fontsize=9,color=gray);fig.text(.075,.04,'Reference engineering drawing  |  Not fabrication qualified  |  Dimensions nominal',fontsize=8,color=gray);fig.text(.925,.04,number,ha='right',fontsize=9,color=navy)
def axis_clean(ax):ax.set_xticks([]);ax.set_yticks([]);[sp.set_visible(False) for sp in ax.spines.values()]
def dim(ax,p0,p1,txt,off=(0,0),size=8):
 ax.annotate('',xy=p1,xytext=p0,arrowprops=dict(arrowstyle='<->',lw=.8,color=gray));ax.text((p0[0]+p1[0])/2+off[0],(p0[1]+p1[1])/2+off[1],txt,ha='center',va='center',color=gray,fontsize=size,bbox=dict(facecolor='white',edgecolor='none',pad=.8))
def block(ax,x,y,w,h,txt,fc='#f0f5f8',ec=blue,size=9):
 ax.add_patch(Rectangle((x,y),w,h,fc=fc,ec=ec,lw=1));ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=size,color=navy)
def arrow(ax,x0,y0,x1,y1):ax.add_patch(FancyArrowPatch((x0,y0),(x1,y1),arrowstyle='-|>',mutation_scale=10,color=gray,lw=1.05))
with PdfPages(P/'blueprint.pdf') as pdf:
 fig=plt.figure(figsize=(8.27,11.69));frame(fig,'D-01','Coupon and mask alignment','Coordinate-defined plan view; all dimensions in micrometres unless noted.')
 ax=fig.add_axes([.08,.54,.84,.30]);ax.set_aspect('equal');axis_clean(ax);ax.set_xlim(-2150,2150);ax.set_ylim(-1220,1220)
 draw(ax,body,'#eef0f4',1,gray);draw(ax,gauge,'#dae9ef',.6);draw(ax,gate,amber)
 for n,p in nets.items():draw(ax,p,'#b68b38')
 for n,x,y in [('I+',-1400,-650),('V-',-1400,650),('V+',1400,-650),('I-',1400,0),('G',1400,650)]:ax.text(x,y,n,ha='center',va='center',fontsize=9,color='white',fontweight='bold')
 ax.axvline(-500,ls='--',color=gray,lw=.8);ax.axvline(500,ls='--',color=gray,lw=.8);dim(ax,(-500,1060),(500,1060),'1,000 gauge',(0,85));dim(ax,(-2000,-1100),(2000,-1100),'4,000 coupon')
 ax.text(0,920,'Free gauge',ha='center',fontsize=9,color=navy);ax.text(-1260,920,'Clamp',ha='center',color=gray);ax.text(1260,920,'Clamp',ha='center',color=gray)
 ax2=fig.add_axes([.10,.13,.52,.38]);axis_clean(ax2);ax2.set_aspect('equal');ax2.set_xlim(-65,65);ax2.set_ylim(-65,65)
 # zoom in crystal frame (undo rotation)
 for l,n,p in shapes:
  if l>=10: draw(ax2,rotate(p,-ROT,origin=(0,0)),colors[l],.5 if l in (12,14) else 1,gray if l in (12,13,14) else None)
 ax2.set_xlim(-58,58);ax2.set_ylim(-50,50);dim(ax2,(-30,-29),(30,-29),'60',(0,-5));dim(ax2,(-10,34),(10,34),'20 sense pitch',(0,5));ax2.text(0,-45,'a-axis →; c-axis ↑',ha='center',color=gray,fontsize=9)
 fig.text(.64,.45,'ACTIVE AREA',color=navy,fontweight='bold',fontsize=10);fig.text(.64,.418,'60 × 20 flake\n30 nm thickness\n3 µm contact fingers\n5 × 22 contact windows\n300 × 300 bond pads\n8 µm nominal fanout\n8 µm optical ROI diameter\nCrystal a-axis: 45° to X',fontsize=9,va='top',linespacing=1.55,color=navy)
 fig.text(.08,.08,f'Geometry check: net separation ≥ {minsep:.3f} µm before GDS quantization.\nTransfer/window/reference layers are identified separately; not a process-qualified photomask.',fontsize=8.5,color=gray)
 pdf.savefig(fig);fig.savefig(P/'layout_plan.pdf');plt.close(fig)
 fig=plt.figure(figsize=(8.27,11.69));frame(fig,'D-02','Stack and mechanical fixture','Cross section is vertically exaggerated; actual layer thicknesses are specified.')
 ax=fig.add_axes([.08,.54,.84,.30]);axis_clean(ax);ax.set_xlim(0,100);ax.set_ylim(0,100)
 for y,h,x,w,col,txt in [(10,16,6,65,'#dce1e8','Polyimide 50 µm'),(26,7,18,40,'#505766','Graphite 10 nm'),(33,8,13,50,'#85b9a3','Bottom hBN 30 nm'),(41,10,22,32,'#648bb7','Ta₂NiSe₅ 30 nm'),(51,7,20,36,'#9bcabc','Top hBN 15 nm')]:
  ax.add_patch(Rectangle((x,y),w,h,fc=col,ec=gray,lw=.6));ax.plot([x+w,72],[y+h/2,y+h/2],color=gray,lw=.6);ax.text(73,y+h/2,txt,va='center',fontsize=8.4,color=navy)
 for x in [24,48]:ax.add_patch(Rectangle((x,47),4,17,fc=amber,ec=gray,lw=.5));ax.add_patch(Rectangle((x-4,58),12,6,fc=amber,ec=gray,lw=.5))
 ax.text(39,70,'Ti 5 / Au 70 nm contacts',ha='center',fontsize=9,color=navy);ax.annotate('Probe',xy=(38,57),xytext=(38,88),ha='center',arrowprops={'arrowstyle':'->','color':blue},color=blue)
 ax2=fig.add_axes([.08,.21,.84,.27]);axis_clean(ax2);ax2.set_xlim(0,100);ax2.set_ylim(0,100)
 block(ax2,1,40,15,22,'Left\npiezo');block(ax2,84,40,15,22,'Right\npiezo');block(ax2,17,29,20,44,'Fixed pad\n+ clamp',fc='#e5e8eb');block(ax2,63,29,20,44,'Fixed pad\n+ clamp',fc='#e5e8eb');ax2.add_patch(Rectangle((37,44),26,14,fc='#dbe9ee',ec=gray));ax2.plot([50,50],[44,58],color=blue,lw=5);dim(ax2,(37,78),(63,78),'1 mm free span',(0,6));arrow(ax2,16,35,6,35);arrow(ax2,84,35,94,35);ax2.text(50,20,'Travel limit ±0.5 µm (relative); force stop 0.2 N',ha='center',fontsize=9,color=navy);ax2.text(50,9,'Displacement + force feedback; strain measured on sample',ha='center',fontsize=8.5,color=gray)
 fig.text(.08,.135,'Design basis: E = 2.5 GPa, ν = 0.34 (nominal coupon only).\n500 µstrain axial → 335 µstrain shear at 45°. Force = 0.125 N.\nClamp geometry, thermal contraction, adhesion and local strain transfer require qualification.',fontsize=9,color=gray,linespacing=1.5)
 pdf.savefig(fig);fig.savefig(P/'stack_fixture.pdf');plt.close(fig)
 fig=plt.figure(figsize=(8.27,11.69));frame(fig,'D-03','Electrical wiring and protection','Passive four-wire circuit; all drive and sense instruments isolated.')
 ax=fig.add_axes([.08,.34,.84,.51]);axis_clean(ax);ax.set_xlim(0,100);ax.set_ylim(0,100)
 block(ax,1,75,18,13,'AC source\n10 mV rms');block(ax,27,75,18,13,'RS\n100 kΩ');arrow(ax,19,81.5,27,81.5);block(ax,52,65,20,25,'4-terminal\nsample\n100 Ω–1 MΩ');arrow(ax,45,81.5,52,81.5)
 block(ax,77,65,22,18,'Differential\nKelvin input\n≥10 GΩ',size=8.3);arrow(ax,72,78,77,78);arrow(ax,72,69,77,69)
 block(ax,1,47,30,17,'Current monitor\n(VSRC − VF+)/RS');ax.plot([19,22,22,16],[81.5,81.5,64,64],color=gray,lw=.9);ax.plot([45,48,48,25,25],[81.5,81.5,70,70,64],color=gray,lw=.9)
 ax.plot([62,62,.4,.4,4,4],[65,36,36,70,70,75],color=gray,lw=1);ax.text(38,32,'I− / isolated analog return',ha='center',fontsize=8,color=gray)
 block(ax,1,9,18,14,'Gate SMU\n±2 V');block(ax,27,9,18,14,'RG\n100 MΩ');arrow(ax,19,16,27,16);block(ax,52,9,20,14,'Graphite\nback gate');arrow(ax,45,16,52,16);block(ax,77,9,22,14,'Leakage trip\n100 pA',size=8.5);arrow(ax,72,16,77,16)
 ax.text(62,52,'V+ and V− are separate sense leads',ha='center',fontsize=8,color=gray)
 fig.text(.08,.28,'Pinout: 1 I+  |  2 V+  |  3 V−  |  4 I−  |  5 GATE  |  6 SHIELD  |  7–8 NC',fontsize=9,color=navy)
 fig.text(.08,.235,'LIMITS AND CHECKS',fontweight='bold',color=navy);fig.text(.08,.207,'• P(sample) ≤ V²/(4RS) = 0.250 nW for passive resistive load.\n• Combined differential input/cable capacitance ≤ 30 pF (measure it).\n• Gate leakage limit 100 pA; independent hard source and shutter limits.\n• AC current monitor includes shunt currents; de-embed before reporting R4.\n• Piezo high-voltage controller is commercially isolated; no common sample ground.',fontsize=9,color=gray,va='top',linespacing=1.55)
 pdf.savefig(fig);fig.savefig(P/'circuit.pdf');plt.close(fig)
 fig=plt.figure(figsize=(8.27,11.69));frame(fig,'D-04','Optical, structural and control architecture','Two physical actuators; independent calibrations are mandatory for conjugate response.')
 ax=fig.add_axes([.08,.33,.84,.51]);axis_clean(ax);ax.set_xlim(0,100);ax.set_ylim(0,100)
 block(ax,0,80,30,14,'Equal-power ±45°\npolarization modulation');block(ax,0,56,30,14,'Opposed piezo\ncalibrated shear');block(ax,38,61,24,27,'Sample cell\n100–400 K\ncommon clock');arrow(ax,30,87,38,80);arrow(ax,30,63,38,68)
 block(ax,70,80,30,14,'Polarimetry / Raman\nelectronic proxy',size=8.4);block(ax,70,56,30,14,'Signed structural\ndiffraction proxy',size=8.4);arrow(ax,62,80,70,87);arrow(ax,62,68,70,63)
 block(ax,38,37,24,14,'Kelvin + gate\nT / strain / power');arrow(ax,50,61,50,51)
 block(ax,0,10,30,17,'Independent drive\ncalibration B');block(ax,70,10,30,17,'Independent readout\ncalibration C');block(ax,38,10,24,17,'Y = C χ B\ncondition + invert');arrow(ax,30,18.5,38,18.5);arrow(ax,70,18.5,62,18.5);arrow(ax,50,37,50,27)
 fig.text(.08,.27,'SEQUENCE',fontweight='bold',color=navy);fig.text(.08,.24,'1  Reference and dark calibration; power, temperature and shear checks.\n2  Drive each physical channel at identical frequency, then reverse and halve.\n3  Independently calibrate B and C; reject rank-deficient or drifting response.\n4  Recover χ only within certified operator-norm error. Test equilibrium separately.\n5  Report constrained curvature, not a microscopic cause without intervention.',fontsize=9,color=gray,va='top',linespacing=1.55)
 fig.text(.08,.09,'Raman is not a substitute for signed structural displacement. Low-frequency lock-in\ndoes not measure THz phonon mass. External registered spectroscopy is a required\ninterface, not an already installed instrument.',fontsize=8.5,color=gray)
 pdf.savefig(fig);fig.savefig(P/'response_architecture.pdf');plt.close(fig)
print(f'Layout checks PASS: {len(shapes)} polygons, min net separation {minsep:.9f} um; quantized min separation {qsep:.9f} um; GDS record parser PASS; blueprint four pages.')
