"""Build an explicitly layer-coded abstract GDSII and publication blueprint.
Only standard Python GDS records; no foundry/PDK sign-off. Coordinates in nm.
"""
import struct, json, datetime, math, hashlib
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
P=Path(__file__).resolve().parent
D=json.loads((P/'physical_route_r09.json').read_text()); V=json.loads((P/'r09_local_checks.json').read_text()); R=V['route']
# GDSII layer semantics: 1 H waveguide outlines, 2 V waveguide outlines,
# 3 interlayer transition placeholders, 10 abstract switch boxes, 20 boundaries.
# No mask stack/materials or validated coupler geometry are implied.
def rec(t,d,data=b''):
    if len(data)%2:data+=b'\0'
    return struct.pack('>HBB',4+len(data),t,d)+data
def i2(*v):return struct.pack('>'+'h'*len(v),*v)
def i4(*v):return struct.pack('>'+'i'*len(v),*v)
def r8(x):
    if x==0:return bytes(8)
    sign=128 if x<0 else 0;x=abs(x);ex=64
    while x<1/16:x*=16;ex-=1
    while x>=1:x/=16;ex+=1
    m=int(round(x*(1<<56)))
    if m==(1<<56):m>>=4;ex+=1
    return bytes([sign|ex])+m.to_bytes(7,'big')
Dtime=i2(*([2026,12,12,0,0,0]*2))
def boundary(layer,b):
    x0,y0,x1,y1=b;assert x1>x0 and y1>y0
    return rec(8,0)+rec(13,2,i2(layer))+rec(14,2,i2(0))+rec(16,3,i4(x0,y0,x1,y0,x1,y1,x0,y1,x0,y0))+rec(17,0)
def sref(name,x,y):return rec(10,0)+rec(18,6,name.encode())+rec(16,3,i4(x,y))+rec(17,0)
def start_cell(n):return rec(5,2,Dtime)+rec(6,6,n.encode())
rects={1:[],2:[],3:[],10:[]}
for a in D['macros']:rects[10].append(a['box_nm'])
for a in D['paths']:
    for layer,x,y,X,Y in a['segments_nm']:
        h=250
        if layer=='H':rects[1].append([min(x,X),y-h,max(x,X),y+h])
        else:rects[2].append([x-h,min(y,Y),x+h,max(y,Y)])
    for x,y in a['interlayer_couplers_nm']:rects[3].append([x-500,y-500,x+500,y+500])
assert {k:len(v) for k,v in rects.items()}=={1:3072,2:1536,3:3072,10:832}
# Exact per-layer overlap/clearance audits of interstage rectangles.
# Different interstage intervals are separated by positive switch macro width.
# Within a channel, all H rows and V columns are distinct and pitch >= 2000 nm.
for k in (1,2,3):
    groups={}
    for b in rects[k]:
        stage=b[0]//288000
        groups.setdefault(stage,[]).append(b)
    # Adjacent stage groups have no shared x interval except macro interfaces; check all using x-sweep.
    ordered=sorted(rects[k]);active=[]
    for b in ordered:
        active=[a for a in active if a[2]+1000>b[0]]
        for a in active:
            dx=max(b[0]-a[2],a[0]-b[2],0);dy=max(b[1]-a[3],a[1]-b[3],0)
            assert max(dx,dy)>=1000,(k,a,b)
        active.append(b)
lib=rec(0,2,i2(600))+rec(1,2,Dtime)+rec(2,6,b'QPIC_R09_ABSTRACT')+rec(3,5,r8(.001)+r8(1e-9))
lib+=start_cell('ABSTRACT_TILE')
for k,bs in rects.items():
    for b in bs:lib+=boundary(k,b)
lib+=rec(7,0)+start_cell('ABSTRACT_100_TILE_ARRAY')
px=3600000;py=530000
for i in range(10):
    for j in range(10):lib+=sref('ABSTRACT_TILE',i*px,j*py)
lib+=rec(7,0)+rec(4,0)
(P/'abstract_route_r09.gds').write_bytes(lib)
# Independent record-structure and geometry round-trip checks (not an external parser).
buf=(P/'abstract_route_r09.gds').read_bytes();i=0;counts={};nrefs=0;layer=None;lasttype=None;cell=None
while i<len(buf):
    size,t,d=struct.unpack_from('>HBB',buf,i);assert size>=4 and size%2==0 and i+size<=len(buf)
    b=buf[i+4:i+size];i+=size
    if t==6:cell=b.rstrip(b'\0').decode()
    if t==13:layer=struct.unpack('>h',b)[0]
    if t==16 and cell=='ABSTRACT_TILE':
        xy=struct.unpack('>'+'i'*(len(b)//4),b);assert len(xy)==10 and xy[:2]==xy[-2:]
        a=[min(xy[::2]),min(xy[1::2]),max(xy[::2]),max(xy[1::2])]
        idx=counts.get(layer,0);assert a==rects[layer][idx];counts[layer]=idx+1
    if t==10:nrefs+=1
    lasttype=t
assert i==len(buf) and lasttype==4 and counts=={k:len(v) for k,v in rects.items()} and nrefs==100
out=dict(scope='abstract GDSII serialization and rectangle checks only; no KLayout foundry DRC or physical LVS',sha256=hashlib.sha256(buf).hexdigest(),layer_polygon_counts=counts,instances=nrefs,array_pitch_nm=[px,py],array_bbox_nm=[0,-1000,9*px+D['tile_bbox_nm'][2],9*py+D['tile_bbox_nm'][3]],minimum_rectangular_same_layer_clearance_nm=1000,byte_count=len(buf))
(P/'abstract_gds_r09_checks.json').write_text(json.dumps(out,indent=2)+'\n')
# Publication blueprint: no visual inference beyond the modeled geometry.
fig=plt.figure(figsize=(11.5,8.1),facecolor='white');gs=fig.add_gridspec(2,2,height_ratios=[1,1],hspace=.41,wspace=.30,left=.07,right=.96,bottom=.09,top=.84)
navy='#123047';teal='#007f83';orange='#d88435';slate='#526674'
fig.text(.07,.95,'QPIC R09 | Readiness and physical interconnect abstraction',fontsize=18,weight='bold',color=navy)
fig.text(.07,.91,'Two-layer coordinate layout and energy-accounted non-destructive readiness. Dimensions are trial values, not PDK sign-off.',fontsize=10,color=slate)
ax=fig.add_subplot(gs[0,0]);ax.set_xlim(0,10);ax.set_ylim(0,6);ax.axis('off');ax.set_title('A. Number-selective readiness instrument',loc='left',weight='bold',fontsize=12,color=navy)
def box(ax,xy,w,h,txt,col=navy,fs=10):
    x,y=xy;ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.08',facecolor='white',edgecolor=col,linewidth=1.5));ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=fs,color=col)
def arrow(ax,x,y,X,Y,col=navy):ax.annotate('',(X,Y),(x,y),arrowprops=dict(arrowstyle='->',lw=1.5,color=col))
box(ax,(.2,3.5),2.0,1.05,'Stored Fock\nstate |0⟩ / |1⟩');box(ax,(3.0,3.5),2.1,1.05,'Controlled\nphase Uθ',teal);box(ax,(6.3,3.5),3.25,1.05,'Stored state → release\nonly if selected');arrow(ax,2.2,4.03,3,4.03);arrow(ax,5.1,4.03,6.3,4.03)
box(ax,(.2,1.25),2.0,1.0,'Probe |α⟩');box(ax,(3.0,1.25),2.1,1.0,'Probe loss ηp');box(ax,(6.3,1.25),3.25,1.0,'Optimal binary POVM\nready flag / reject',orange);arrow(ax,2.2,1.75,3,1.75,teal);arrow(ax,5.1,1.75,6.3,1.75,teal);arrow(ax,4.05,3.5,4.05,2.25,teal);arrow(ax,7.92,2.25,7.92,3.5,orange)
ax.text(.2,.28,'Physical requirement: mode-independent phase, no stored-photon loss.\nProbe discrimination and downstream loss are separate budgets.',fontsize=9,color=slate)
ax=fig.add_subplot(gs[0,1]);ax.set_title('B. Cross-layer connection rule',loc='left',weight='bold',fontsize=12,color=navy);ax.set_xlim(-.3,7.7);ax.set_ylim(-.4,7.5);ax.set_aspect('equal');ax.axis('off')
# Schematic of four distinct endpoint rows, unique vertical columns; crossings at different layers.
for j,(y0,y1) in enumerate([(0,7),(2,5),(4,1),(6,3)]):
    xm=1.6+j*1.3; ax.plot([0,xm],[y0,y0],lw=2.8,color=teal);ax.plot([xm,xm],[y0,y1],lw=2.8,color=orange);ax.plot([xm,7],[y1,y1],lw=2.8,color=teal);ax.scatter([xm,xm],[y0,y1],s=40,marker='s',color=navy,zorder=5)
ax.text(0,-.25,'Source pins',ha='left',fontsize=9);ax.text(7,-.25,'Target pins',ha='right',fontsize=9);ax.text(3.5,7.35,'H: teal   V: orange   transition: square',ha='center',fontsize=9,color=slate)
ax=fig.add_subplot(gs[1,0]);ax.set_title('C. One 128-port tile (coordinate projection)',loc='left',weight='bold',fontsize=12,color=navy)
for b in rects[10]:ax.add_patch(Rectangle((b[0]/1e6,b[1]/1e6),(b[2]-b[0])/1e6,(b[3]-b[1])/1e6,facecolor=navy,edgecolor='none',alpha=.85))
# Render a deterministic subset to retain legibility; full polygons in GDS.
for a in D['paths'][::16]:
    for ly,x,y,X,Y in a['segments_nm']:ax.plot([x/1e6,X/1e6],[y/1e6,Y/1e6],lw=.45,color=teal if ly=='H' else orange,alpha=.6)
ax.set_xlim(-.02,3.51);ax.set_ylim(-.012,.525);ax.set_xlabel('x (mm)');ax.set_ylabel('y (mm)');ax.set_yticks([0,.25,.5]);ax.grid(alpha=.13);ax.text(.02,.95,'13 stages • 832 macros • 1,536 links\n3.486 × 0.512 mm bounding box',transform=ax.transAxes,va='top',fontsize=9,bbox=dict(facecolor='white',alpha=.92,edgecolor='none'))
ax=fig.add_subplot(gs[1,1]);ax.set_title('D. Post-flag route budget',loc='left',weight='bold',fontsize=12,color=navy);ax.axis('off')
ax.text(0,.91,'10,000 delivered photons / 99% joint target',transform=ax.transAxes,color=navy,weight='bold',fontsize=11)
lines=[('Allowed total loss / photon',f"{R['postflag_budget_dB']:.3e} dB"),('Switch-only allowance / stage',f"{R['only_switch_budget_each_dB']:.3e} dB"),('Layer transitions / path','24'),('External waveguide length','3.120–4.488 mm'),('Illustrative scalar-loss route',f"{R['min_route_loss_dB']:.5f}–{R['max_route_loss_dB']:.5f} dB")]
for j,(l,v) in enumerate(lines):
    y=.77-j*.125;ax.text(0,y,l,transform=ax.transAxes,fontsize=10,color=slate);ax.text(1,y,v,transform=ax.transAxes,ha='right',fontsize=10,color=navy,weight='bold')
ax.text(0,.04,'Abstract geometry only: no qualified optical switch,\nvertical transition, PDK, thermal stack or fabrication release.',transform=ax.transAxes,fontsize=9,color=slate)
fig.savefig(P/'blueprint_r09.pdf');fig.savefig(P/'blueprint_r09.png',dpi=165);plt.close(fig)
print(json.dumps(out,indent=2))
