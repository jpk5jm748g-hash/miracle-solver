"""Dimensioned functional design and synthetic test geometry. Not a foundry mask."""
import json,csv,struct,math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,FancyBboxPatch
P=Path(__file__).resolve().parent;r=json.loads((P/'results_r09.json').read_text());s=json.loads((P/'synthesis_r09.json').read_text());e=json.loads((P/'electrostatic_r09.json').read_text());p=r['params'];b=r['best'];f=s['flux_audit']
fig=plt.figure(figsize=(11.7,8.3));gs=fig.add_gridspec(2,2,left=.07,right=.96,bottom=.11,top=.87,hspace=.48,wspace=.34)
fig.text(.07,.95,'NAT R09 | fixed-frequency transfer cell',fontsize=20,weight='bold');fig.text(.07,.912,'DIMENSIONED REFERENCE DESIGN  /  NOT FOUNDRY-RELEASED',fontsize=10,color='#a34b25')
a=fig.add_subplot(gs[0,:]);a.set(xlim=(0,12),ylim=(0,4));a.axis('off')
def box(ax,x,y,w,h,t,col='#e5eef4'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.04,rounding_size=.08',facecolor=col,edgecolor='#37536a'));ax.text(x+w/2,y+h/2,t,fontsize=10,ha='center',va='center')
def line(x,y,xx,yy,label=None):
 a.plot([x,xx],[y,yy],color='#426078',lw=1.5)
 if label:a.text((x+xx)/2,(y+yy)/2+.15,label,ha='center',fontsize=9)
box(a,.3,2.1,2.4,.95,'S: fixed 5 GHz\nsource p = 0.8');box(a,4.8,2.1,2.4,.95,'C: tunable bus\n5.9975 → 5.3208 GHz','#fff1da');box(a,9.3,2.1,2.4,.95,'B: fixed 5 GHz\nstorage at 50 mK')
line(2.7,2.58,4.8,2.58,'50 MHz');line(7.2,2.58,9.3,2.58,'50 MHz');line(1.5,3.05,1.5,3.56);line(1.5,3.56,10.5,3.56,'direct 2.5 MHz');line(10.5,3.56,10.5,3.05)
box(a,.3,.4,2.4,.85,'Resource donor / XY\ncount preparation','#f4f4f4');box(a,4.8,.4,2.4,.85,'Flux loop M = 5 pH\n85.78 µA peak','#fff1da');box(a,9.3,.4,2.4,.85,'Readout + isolation\nR08 filter target','#f4f4f4')
line(1.5,1.25,1.5,2.1);line(6,1.25,6,2.1);line(10.5,1.25,10.5,2.1)
a=fig.add_subplot(gs[1,0]);a.set_title('3D extraction fixture | top view (µm)',loc='left',fontsize=11,weight='bold');a.set(xlim=(-18,354),ylim=(-18,164),aspect='equal');a.set_xlabel('x (µm)');a.set_ylabel('y (µm)');a.add_patch(Rectangle((0,0),336,144,fill=False,ls='--',ec='#6c7480'));colors=['#557e9c','#c98a47','#557e9c']
for cx,name,col in zip([72,168,264],['S','C','B'],colors):
 a.add_patch(Rectangle((cx-40,32),80,80,fc=col,ec='#34495e'));a.text(cx,72,name,ha='center',va='center',fontsize=12,color='white',weight='bold')
a.text(168,150,'80 × 80 pads; 16 gap; z = 4',ha='center',fontsize=8);a.text(168,-10,'εr = 3.9 slab, PEC bottom / side / lid',ha='center',fontsize=8)
a=fig.add_subplot(gs[1,1]);a.set_title('Package envelope | 6 × 6 × 1.2 mm',loc='left',fontsize=11,weight='bold');a.set(xlim=(0,6),ylim=(0,6),aspect='equal');a.set_xlabel('mm');a.set_ylabel('mm');a.add_patch(Rectangle((.05,.05),5.9,5.9,fill=False,ec='#37536a',lw=2));a.add_patch(Rectangle((2.832,2.928),.336,.144,fc='#557e9c',ec='black'));a.text(3,3.3,'active fixture',ha='center',fontsize=8);a.plot([0.1,2.8],[3,3],ls='--',color='#697f8c');a.plot([3.2,5.9],[3,3],ls='--',color='#697f8c');a.plot([3,3],[0.1,2.9],ls='--',color='#c98a47');a.text(1.2,3.2,'S port',ha='center',fontsize=8);a.text(4.8,3.2,'B port',ha='center',fontsize=8);a.text(3.2,1.1,'bus flux',fontsize=8);a.text(3,5.35,'empty-box lower bound 10.329 GHz',ha='center',fontsize=9);a.text(3,.45,'Dashed routes are allocations only',ha='center',fontsize=8,color='#a34b25')
fig.text(.07,.055,'Supplementary MIM capacitances: see BOM_r09.csv. Junctions, actual routes, filters, package feedthroughs and process rules are not extracted.',fontsize=8.5,color='#a34b25')
for ext in ['pdf','svg']:fig.savefig(P/f'device_blueprint_r09.{ext}',bbox_inches='tight',pad_inches=.25)
plt.close(fig)
# 3-pad GDSII geometry, same as the local electrostatic model. Not production mask.
def rec(typ,dt,payload=b''):return struct.pack('>HBB',len(payload)+4,typ,dt)+payload
def i2(*x):return struct.pack('>'+len(x)*'h',*x)
def i4(*x):return struct.pack('>'+len(x)*'i',*x)
def st(x):b=x.encode();return b+(b'\0' if len(b)%2 else b'')
def real8(x):
 if x==0:return b'\0'*8
 ex=64;sign=0x80 if x<0 else 0;x=abs(x)
 while x>=1:x/=16;ex+=1
 while x<1/16:x*=16;ex-=1
 return bytes([sign|ex])+int(x*2**56).to_bytes(7,'big')
def rect(layer,x0,y0,x1,y1):
 xy=[x0,y0,x1,y0,x1,y1,x0,y1,x0,y0];return rec(8,0)+rec(13,2,i2(layer))+rec(14,2,i2(0))+rec(16,3,i4(*[round(x*1000) for x in xy]))+rec(17,0)
t=i2(*([2026,12,14,0,0,0]*2));data=rec(0,2,i2(600))+rec(1,2,t)+rec(2,6,st('NAT_R09_TEST'))+rec(3,5,real8(.001)+real8(1e-9))+rec(5,2,t)+rec(6,6,st('R09_3PAD_FIXTURE'))
rects=[(1,x-40,32,x+40,112) for x in [72,168,264]];rects+=[(100,0,0,336,144)]
for q in rects:data+=rect(*q)
data+=rec(7,0)+rec(4,0);(P/'active_pad_fixture_r09.gds').write_bytes(data)
ix=count=0
while ix<len(data):
 ln,typ,dt=struct.unpack_from('>HBB',data,ix);assert ln>=4 and ln%2==0 and ix+ln<=len(data);count+=int(typ==8);ix+=ln
assert ix==len(data) and count==4 and min(rects[i+1][1]-rects[i][3] for i in range(2))==16
with open(P/'layout_coordinates_r09.csv','w') as o:
 w=csv.writer(o);w.writerow(['layer','x0_um','y0_um','x1_um','y1_um','qualification']);w.writerows([(*x,'active pad test only' if x[0]==1 else 'nonfabrication boundary marker') for x in rects])
# summary plots
x=np.loadtxt(P/'waveform_r09.csv',delimiter=',',skiprows=1);fig,ax=plt.subplots(1,2,figsize=(11,4.3),layout='constrained');
for j,l in zip(range(1,4),['Source','Battery','Bus']):ax[0].plot(x[:,0],x[:,j],label=l)
ax[0].set(xlabel='time (ns)',ylabel='excited population',title='Three-mode pulse: local GKSL model');ax[0].legend();ax[0].grid(alpha=.2)
rr=[z for z in f['recovery'] if z['R_ohm']>0];ax[1].loglog([z['R_ohm'] for z in rr],[z['eta_upper_model'] for z in rr],'o-');ax[1].set(xlabel='series resistance (ohm)',ylabel='delivered exergy / (source exergy + R loss)',title='Unrecovered series loss only');ax[1].grid(alpha=.2,which='both');fig.savefig(P/'simulation_summary_r09.pdf');plt.close(fig)
print('R09 blueprint and 4-record-polygon GDS geometry verified. No process DRC.')
