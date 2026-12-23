"""Dimensioned GDSII optical-core draft; non-PDK layers, no BEOL/DRC sign-off."""
import json,math,struct,csv,datetime
from pathlib import Path
import numpy as np
from shapely.geometry import Polygon,LineString
from shapely.ops import unary_union
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import Polygon as MPolygon
p=Path(__file__).parent;d=json.loads((p/'design_R8.json').read_text());s=json.loads((p/'simulation_R8.json').read_text());R=d['bend_radius_um'];w=d['core_width_um'];a=s['straight_um'];g=s['chosen']['gap_um'];pitch=s['pitch_um'];lam=s['lambda_g_um'];h=R+a/2;N=d['nx'];M=d['ny'];separation=5*pitch+2*h+60; margin=25
polys=[]; objects=[]; heaters=[]; terminals=[]; rings=[]
def transform(xy,c,rot=0):
 c0,s0=math.cos(rot),math.sin(rot);return np.asarray(xy)@np.array([[c0,s0],[-s0,c0]])+np.asarray(c)
def addpoly(xy,layer,group):
 xy=np.round(np.asarray(xy)*1000)/1000;pg=Polygon(xy);assert pg.is_valid and pg.area>0,(group,layer);polys.append((xy,layer,group));return pg
def rect(x1,y1,x2,y2):return np.array([[x1,y1],[x2,y1],[x2,y2],[x1,y2]])
def ring(name,c,top,bot,rot,kind):
 # Eight adjoining sectors, rounded to 1 nm on export.
 gg=[];L=h;T=top-R;B=-bot+R
 for r in [rect(-a/2,top-w/2,a/2,top+w/2),rect(-a/2,-bot-w/2,a/2,-bot+w/2),rect(h-w/2,B,h+w/2,T),rect(-h-w/2,B,-h+w/2,T)]:gg.append(addpoly(transform(r,c,rot),1,name))
 for cx,cy,th0 in [(a/2,T,0),(-a/2,T,90),(-a/2,B,180),(a/2,B,270)]:
  t=np.linspace(math.radians(th0),math.radians(th0+90),33);xy=np.vstack([np.column_stack((cx+(R+w/2)*np.cos(t),cy+(R+w/2)*np.sin(t))),np.column_stack((cx+(R-w/2)*np.cos(t[::-1]),cy+(R-w/2)*np.sin(t[::-1])))])
  gg.append(addpoly(transform(xy,c,rot),1,name))
 geom=unary_union(gg);assert geom.is_valid;objects.append((name,geom));rings.append(dict(name=name,kind=kind,x_um=c[0],y_um=c[1],rotation_deg=rot*180/math.pi,centerline_length_um=2*a+2*(top+bot-2*R)+2*math.pi*R))
def heater(name,c,rot,yy,rail):
 xy=transform(rect(-4,yy-.5,4,yy+.5),c,rot);addpoly(xy,10,name);pc=transform([[0,yy]],c,rot)[0];heaters.append(dict(id=len(heaters),rail=rail,name=name,x_um=float(pc[0]),y_um=float(pc[1]),resistance_ohm=500,length_um=8,width_um=1,sheet_resistance_target_ohm_sq=62.5))
for rail in range(2):
 oy=rail*separation
 for y in range(M):
  for x in range(N):
   c=(x*pitch,y*pitch+oy);name=f'R{rail}_S{x}_{y}';ring(name,c,h,h,0,'site');heater(name+'_H',c,0,h,rail)
   for typ,dx,dy,rot in [('H',1,0,0),('V',0,1,math.pi/2)]:
    if x+dx>=N or y+dy>=M:continue
    c=((x+.5*dx)*pitch,(y+.5*dy)*pitch+oy);phi=((y%4+2)%4-2)*math.pi/2 if typ=='H' else 0;delta=phi*lam/(2*math.pi);top=h+lam/8+delta/2;bot=h+lam/8-delta/2;name=f'R{rail}_{typ}{x}_{y}';ring(name,c,top,bot,rot,'link');heater(name+'_A',c,rot,top,rail);heater(name+'_B',c,rot,-bot,rail)
 for side,x0,sign in [('LEFT',-h-w-g,-1),('RIGHT',(N-1)*pitch+h+w+g,1)]:
  # Facing straight at x0; radius-6 um bends away from ring; four independent external bus ends/rail.
  t=np.linspace(0,np.pi/2,33);bottom=np.column_stack((x0+sign*R*(1-np.cos(t)),oy-a/2-R*np.sin(t)));top=np.column_stack((x0+sign*R*(1-np.cos(t)),oy+a/2+R*np.sin(t)));xe=x0+sign*(R+margin)
  points=np.vstack([[xe,bottom[-1,1]],bottom[::-1],top,[xe,top[-1,1]]]);pg=LineString(points).buffer(w/2,cap_style=2,join_style=1);name=f'R{rail}_BUS_{side}';geom=addpoly(np.asarray(pg.exterior.coords)[:-1],1,name);objects.append((name,geom))
  for k,pt in enumerate([points[0],points[-1]]):terminals.append(dict(name=name+f'_P{k}',x_um=float(pt[0]),y_um=float(pt[1]),note='bare strip termination; fiber/grating/taper not included'))
# Independent inter-object geometry checks at the exported 1-nm grid.
min_gap=1e9;pair=None
for i,(ni,gi) in enumerate(objects):
 for nj,gj in objects[i+1:]:
  dist=gi.distance(gj)
  if dist<min_gap:min_gap=dist;pair=(ni,nj)
  assert dist>0,(ni,nj,'overlap')
assert min_gap>=g-.002,(min_gap,g,pair)
bounds=unary_union([o[1] for o in objects]).bounds; assert len(rings)==192 and len(heaters)==312 and len(terminals)==8
# Standard GDSII records; polygon coordinates in 1-nm DBU.
def rec(tag,dt,data=b''):
 if len(data)%2:data+=b'\0'
 return struct.pack('>HBB',4+len(data),tag,dt)+data
def shorts(*v):return struct.pack('>'+str(len(v))+'h',*v)
def gdsreal(x):
 if not x:return b'\0'*8
 sign=0x80 if x<0 else 0;x=abs(x);e=64
 while x>=1:x/=16;e+=1
 while x<1/16:x*=16;e-=1
 return bytes([sign|e])+int(x*2**56).to_bytes(7,'big')
t=shorts(*([2026,12,3,0,0,0]*2));out=rec(0,2,shorts(600))+rec(1,2,t)+rec(2,6,b'TOPO_QPIC_R8_DRAFT')+rec(3,5,gdsreal(.001)+gdsreal(1e-9))+rec(5,2,t)+rec(6,6,b'DUAL_RAIL_DRAFT')
for xy,l,_ in polys:
 xy=np.vstack([xy,xy[0]]);ij=np.rint(xy*1000).astype('>i4');out+=rec(8,0)+rec(13,2,shorts(l))+rec(14,2,shorts(0))+rec(16,3,ij.tobytes())+rec(17,0)
out+=rec(7,0)+rec(4,0);(p/'topoqpic_R8_optical_draft.gds').write_bytes(out)
# Independent record structure parse and coordinate closure (not a foundry DRC).
i=0;nb=0
while i<len(out):
 n,tag,dt=struct.unpack('>HBB',out[i:i+4]);assert n>=4 and n%2==0 and i+n<=len(out)
 if tag==16:
  xy=np.frombuffer(out[i+4:i+n],dtype='>i4').reshape(-1,2);assert len(xy)>=4 and np.array_equal(xy[0],xy[-1]);nb+=1
 i+=n
assert i==len(out) and nb==len(polys)
for f,rows in [('ring_coordinates_R8.csv',rings),('heater_pinmap_R8.csv',heaters),('optical_ports_R8.csv',terminals)]:
 with (p/f).open('w') as fo:wr=csv.DictWriter(fo,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
summary=dict(scope='1-nm grid optical core and heater marker draft; no metal routing, taper, PDK or foundry DRC',rings=len(rings),heater_markers=len(heaters),bus_waveguides=4,optical_terminals=len(terminals),polygon_count=nb,min_inter_object_core_gap_um=min_gap,closest_pair=pair,core_bbox_um=list(bounds),core_width_um=bounds[2]-bounds[0],core_height_um=bounds[3]-bounds[1],layers={'1/0':'optical strip core','10/0':'heater target marker; not a validated fabrication layer'},gds_record_check='PASS',all_core_objects_disjoint=True)
(p/'layout_R8.json').write_text(json.dumps(summary,indent=2));print(summary)
# A4 layout view with zoom of calibrated unit cell and full two-rail chip.
fig=plt.figure(figsize=(8.27,11.69));gs=fig.add_gridspec(2,2,height_ratios=[3,1.35],left=.09,right=.96,bottom=.08,top=.9,wspace=.25,hspace=.35)
fig.suptitle('TOPO-QPIC R8 | Calibrated optical-core layout draft',fontsize=15,fontweight='bold',y=.962)
fig.text(.09,.928,'SOI 480 × 220 nm • 200 nm gap • 6 µm bend • 1 nm export grid',fontsize=9)
ax=fig.add_subplot(gs[0,:]);ax.set_aspect('equal');ax.set_title('A. Two independently routed six-by-six ring arrays',loc='left',fontsize=11)
def plot(ax,subset,show_heater=True):
 for xy,l,name in subset:
  if l==10 and not show_heater:continue
  fc=('#b66c2f' if l==10 else '#245782' if '_S' in name else '#41928d')
  ax.add_patch(MPolygon(xy,closed=True,facecolor=fc,edgecolor='none',alpha=.85 if l==10 else 1))
plot(ax,polys);ax.set_xlim(bounds[0]-5,bounds[2]+5);ax.set_ylim(bounds[1]-5,bounds[3]+5);ax.set_xlabel('x (µm)');ax.set_ylabel('y (µm)');ax.tick_params(labelsize=8)
ax=fig.add_subplot(gs[1,0]);ax.set_aspect('equal');ax.set_title('B. Site/link coupling detail',loc='left',fontsize=10);plot(ax,[q for q in polys if q[2].startswith(('R0_S0_0','R0_H0_0','R0_S1_0'))]);ax.set_xlim(8,15);ax.set_ylim(-5,5);ax.set_xlabel('x (µm)');ax.set_ylabel('y (µm)');ax.tick_params(labelsize=7)
ax=fig.add_subplot(gs[1,1]);ax.axis('off');ax.set_title('C. Design dimensions',loc='left',fontsize=10);text=f"Site circumference: {s['Lsite_um']:.6f} µm\nLink circumference: {s['Llink_um']:.6f} µm\nPitch: {pitch:.6f} µm\nStraight: {a:.6f} µm\nPower coupling: {s['chosen']['K']:.6f}\nCore bbox: {summary['core_width_um']:.1f} × {summary['core_height_um']:.1f} µm\n192 rings / 312 heater markers\n4 buses / 8 bare terminals\nMin grid core gap: {min_gap*1000:.1f} nm";ax.text(0,.97,text,va='top',fontsize=8.5,linespacing=1.5)
fig.text(.09,.035,'Figure R8.2 | Dimensioned core draft. Heater polygons mark targets only. External source/detector, taper, routing and foundry DRC are not released.',fontsize=7,color='#455a64')
fig.savefig(p/'layout_R8.pdf');fig.savefig(p/'layout_R8.png',dpi=160);plt.close(fig)
