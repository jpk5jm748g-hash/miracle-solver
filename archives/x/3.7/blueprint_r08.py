"""Generate dimensioned concept drawing and a generic CPW coupon GDSII (not production mask)."""
from pathlib import Path
import json,struct,math,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
P=Path(__file__).resolve().parent
r=json.loads((P/'results_r08.json').read_text());l=r['layout']; f=r['filter']['synthesis'];
fig=plt.figure(figsize=(12,8.2),facecolor='white');gs=fig.add_gridspec(2,2,height_ratios=[1.05,1],left=.06,right=.96,top=.88,bottom=.09,hspace=.40,wspace=.30)
a=fig.add_subplot(gs[0,:]);a.set(xlim=(0,12),ylim=(0,4.3));a.axis('off')
fig.text(.06,.95,'NAT R08 | reference architecture and mask-development preflight',fontsize=18,weight='bold');fig.text(.06,.915,'Functional schematic • synthetic stack • not released for fabrication',fontsize=10,color='#9b4226')
def box(ax,x,y,w,h,t,fc='#e8eff6',fs=9):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.04,rounding_size=.08',facecolor=fc,edgecolor='#3c5066',linewidth=1));ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=fs)
def line(ax,x,y,xx,yy,s=None):
    ax.plot([x,xx],[y,yy],color='#34465d',lw=1.5)
    if s:ax.text((x+xx)/2,(y+yy)/2+.12,s,ha='center',fontsize=8)
box(a,.2,2.65,2.1,.95,'R07 source SQUID\n5.5 → 5 GHz\n16.713 nA × 2')
box(a,4.05,2.65,2.1,.95,'R07 storage\n5 GHz\n27.891 nA')
line(a,2.3,3.13,4.05,3.13,'0.155 fF target')
box(a,.2,.6,2.1,.95,'Bidirectional flux driver\n10 nH trial loop\n192.35 µA peak','#fff0db');line(a,1.25,1.55,1.25,2.65)
box(a,4.05,.6,2.1,.95,'XY / state readout\n0.05 fF drive targets\nenergy audit','#fff0db');line(a,5.1,1.55,5.1,2.65)
box(a,7.1,2.65,2.1,.95,'Readout mode\n6.5 / 6.8 GHz\n500 fF target')
box(a,9.75,2.65,2.05,.95,'Filter mode\n100 MHz linewidth\n50 Ω transformed load')
line(a,6.15,3.13,7.1,3.13);line(a,9.2,3.13,9.75,3.13,'7 MHz')
a.text(6.7,3.85,'Per-port model: g/2π = 30 MHz',fontsize=8.5)
a.text(7.1,1.68,'Readout network synthesis',weight='bold',fontsize=10)
a.text(7.1,1.40,'S: 1.199 nH, 1.077 fF intermode, 61.86 fF port',fontsize=8.5)
a.text(7.1,1.15,'B: 1.096 nH, 1.029 fF intermode, 59.13 fF port',fontsize=8.5)
a.text(7.1,.77,'Capacitances are pre-fit effective targets; retune after extraction.',fontsize=8,color='#9b4226')
a=fig.add_subplot(gs[1,0]);a.set(xlim=(-40,40),ylim=(-21,55),aspect='equal');a.axis('off');a.set_title('CPW coupon cross-section (µm)',loc='left',fontsize=11,weight='bold')
a.add_patch(Rectangle((-40,-18),80,18,facecolor='#d8e8f2',edgecolor='#63849e'));a.text(0,-11,'Si, εr = 11.7 (assumed)',ha='center',fontsize=9)
for x,w in [(-40,29),(-5,10),(11,29)]:a.add_patch(Rectangle((x,0),w,1.2,facecolor='#425a70'))
for x1,x2,label in [(-5,5,'10'),(5,11,'6'),(-11,-5,'6')]:a.annotate('',xy=(x2,10),xytext=(x1,10),arrowprops=dict(arrowstyle='<->',lw=.8));a.text((x1+x2)/2,12,label,ha='center',fontsize=8)
a.text(0,27,f"Z₀ = {l['analytic_Z_ohm']:.2f} Ω   C′ = {l['analytic_C_pF_per_m']:.2f} pF/m",ha='center',fontsize=10);a.text(0,21,'Zero-thickness, semi-infinite dielectric idealization',ha='center',fontsize=8)
a.text(0,36,'Metal thickness drawing exaggerated',ha='center',fontsize=8,color='#9b4226')
a=fig.add_subplot(gs[1,1]);a.axis('off');a.set_title('Top-view coupon and length references',loc='left',fontsize=11,weight='bold');a.set(xlim=(-20,520),ylim=(-120,160));a.add_patch(Rectangle((0,11),l['shunt_length_um'],55,fc='#425a70'));a.add_patch(Rectangle((0,-66),l['shunt_length_um'],55,fc='#425a70'));a.add_patch(Rectangle((0,-5),l['shunt_length_um'],10,fc='#d97732'));a.annotate('',xy=(l['shunt_length_um'],89),xytext=(0,89),arrowprops=dict(arrowstyle='<->'));a.text(l['shunt_length_um']/2,102,f"{l['shunt_length_um']:.2f} µm (unloaded C target)",ha='center',fontsize=9)
a.text(0,-89,'Readout straight-equivalent quarter-wave lengths:',fontsize=8.8);a.text(0,-106,f"S {l['readout_lengths_mm'][0]:.3f} mm • B {l['readout_lengths_mm'][1]:.3f} mm",fontsize=9)
fig.text(.06,.045,'Mask coupon only: three straight metal polygons. Josephson overlaps, junction dielectric, ground bridges, launch, package, and DRC are not process-qualified.',fontsize=8.5,color='#9b4226')
for ext in ['pdf','svg']:fig.savefig(P/f'device_blueprint_r08.{ext}',bbox_inches='tight',pad_inches=.3)
plt.close(fig)
# Minimal GDSII writer for a unit-test coupon. Units: 1 micron user, 1 nm database.
def rec(typ,dt,payload=b''):
    assert (len(payload)%2)==0;return struct.pack('>HBB',len(payload)+4,typ,dt)+payload
def i2(*x):return struct.pack('>'+len(x)*'h',*x)
def i4(*x):return struct.pack('>'+len(x)*'i',*x)
def s(x):
    b=x.encode('ascii');return b+(b'\x00' if len(b)%2 else b'')
def real8(x):
    if not x:return b'\0'*8
    exp=64;sign=0x80 if x<0 else 0;x=abs(x)
    while x>=1:x/=16;exp+=1
    while x<1/16:x*=16;exp-=1
    return bytes([sign|exp])+int(x*2**56).to_bytes(7,'big')
def rectangle(layer,x0,y0,x1,y1):
    xy=[x0,y0,x1,y0,x1,y1,x0,y1,x0,y0];q=[round(x*1000) for x in xy]
    return rec(8,0)+rec(13,2,i2(layer))+rec(14,2,i2(0))+rec(16,3,i4(*q))+rec(17,0)
times=i2(*( [2026,12,12,0,0,0]*2));data=rec(0,2,i2(600))+rec(1,2,times)+rec(2,6,s('NAT_R08_COUPON'))+rec(3,5,real8(.001)+real8(1e-9))+rec(5,2,times)+rec(6,6,s('CPW_COUPON_NOT_PRODUCTION'))
length=l['shunt_length_um'];rects=[(1,0,-5,length,5),(1,0,11,length,66),(1,0,-66,length,-11)]
for rect in rects:data+=rectangle(*rect)
data+=rec(7,0)+rec(4,0);(P/'cpw_coupon_r08.gds').write_bytes(data)
# Record-level structural check and geometry checks, NOT foundry DRC.
idx=0;poly=0
while idx<len(data):
    ln,typ,dt=struct.unpack_from('>HBB',data,idx);assert ln>=4 and ln%2==0 and idx+ln<=len(data)
    if typ==8:poly+=1
    idx+=ln
assert idx==len(data) and poly==3 and rects[1][2]-rects[0][4]==6
with (P/'layout_coordinates_r08.csv').open('w') as o:
    w=csv.writer(o);w.writerow(['layer','x0_um','y0_um','x1_um','y1_um','qualification']);w.writerows([(*x,'coupon only') for x in rects])
print('GDSII record check PASS: 3 polygons; 1 nm grid; 6 um ideal gap. Not foundry DRC.')
