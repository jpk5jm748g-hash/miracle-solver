import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Circle
from pathlib import Path
D=json.load(open('design.json'))
plt.rcParams.update({'font.size':9,'pdf.fonttype':42})
f=plt.figure(figsize=(8.0,10.7)); gs=f.add_gridspec(4,1,height_ratios=[1.15,1.1,1.25,0.65],hspace=.55)
ax=f.add_subplot(gs[0]); ax.set_title('A  |  Active double-dot tile: ideal surface electrode layout',loc='left',weight='bold'); ax.set_aspect('equal'); ax.set_xlim(-150,150);ax.set_ylim(-66,66);ax.set_xlabel('x (nm)');ax.set_ylabel('y (nm)')
for x,name,c,w in [(-45,'P1','#cfac58',44),(0,'B12','#c97737',40),(45,'P2','#cfac58',44)]:
 ax.add_patch(Rectangle((x-w/2,-36),w,72,fc=c,ec='#323b45'));ax.text(x,0,name,ha='center',va='center',weight='bold')
for x in [-45,45]: ax.add_patch(Circle((x,-19),6,fc='#247c87',ec='white'))
ax.annotate('',(-45,-48),(45,-48),arrowprops={'arrowstyle':'<->'});ax.text(0,-58,'90 nm pitch',ha='center',fontsize=8);ax.text(0,53,'Grounded screening boundary outside patches',ha='center',fontsize=8)
ax=f.add_subplot(gs[1]);ax.set_title('B  |  Vertical stack and numerical boundaries',loc='left',weight='bold'); ax.set_xlim(-150,150);ax.set_ylim(165,-15);ax.set_ylabel('Depth (nm)');ax.set_xticks([])
z=0
for (d,eps,name),col in zip(D['layers'],['#e9dfb9','#9abdd0','#5da59d','#c6d3da']):
 ax.add_patch(Rectangle((-145,z),290,d,fc=col,ec='white'));ax.text(147,z+d/2,f'{name} / {d} nm',ha='right',va='center',fontsize=8);z+=d
for x,c,w in [(-45,'#cfac58',44),(0,'#c97737',40),(45,'#cfac58',44)]:ax.add_patch(Rectangle((x-w/2,-8),w,8,fc=c,ec='black',lw=.5))
ax.plot([-45,45],[39,39],'o',color='#163f57');ax.text(-140,44,'z = 39 nm',fontsize=8);ax.text(-140,155,'Dirichlet ground at z = 160 nm',fontsize=8)
ax=f.add_subplot(gs[2]);ax.set_title('C  |  Control and readout circuit: ideal lumped specification',loc='left',weight='bold');ax.set_xlim(0,10);ax.set_ylim(0,5.2);ax.axis('off')
def box(x,y,w,h,s):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.04',fc='#e6eef2',ec='#496478'));ax.text(x+w/2,y+h/2,s,ha='center',va='center',fontsize=8)
def arr(x,y,X,Y):ax.annotate('',(X,Y),(x,y),arrowprops={'arrowstyle':'->','color':'#496478','lw':1.2})
box(.1,3.55,1.65,1.0,'FPGA / DAC\n16 bit, 0.2 V span');box(2.05,3.55,2.1,1,'3 x RC low-pass\n50 ohm / 2 pF');box(4.45,3.55,2.0,1,'P1, B12, P2\nactive tile');box(7,3.55,2.7,1,'EDSR microwave drive\nlocal address control*');arr(1.75,4.05,2.05,4.05);arr(4.15,4.05,4.45,4.05);arr(7,4.05,6.45,4.05)
box(4.45,1.65,2,1.1,'Spin-to-charge*\nsensor / RF tank\n390 nH, 1 pF');box(7,1.65,2.7,1.1,'Cryogenic amplifier*\nADC / threshold');arr(5.45,3.55,5.45,2.75);arr(6.45,2.2,7,2.2);box(.1,1.65,3.8,1.1,'Syndrome / feedback controller\nreset and pulse scheduling*');arr(7,1.65,7,.9);arr(7,.9,2,.9);arr(2,.9,2,1.65);arr(.9,2.75,.9,3.55)
ax.text(.1,.25,'* Functional block, not a transistor-level or fabrication-certified circuit.',fontsize=8,color='#46515a')
ax=f.add_subplot(gs[3]);ax.set_title('D  |  Proposed scalable module (not a solved 6-dot electrostatic layout)',loc='left',weight='bold');ax.axis('off');ax.set_xlim(-.8,6.8);ax.set_ylim(-.5,1.5)
for i in range(6):
 if i<5:ax.plot([i,i+1],[.5,.5],color='#d49a49',lw=3)
 ax.add_patch(Circle((i,.5),.23,fc='#5da59d',ec='#163f57'));ax.text(i,.5,str(i+1),ha='center',va='center',color='white')
ax.text(2.5,-.22,'Five data spins + one reusable syndrome ancilla; routing/reset unverified',ha='center',fontsize=8)
f.suptitle('GTSM V30  /  Silicon spin-qubit reference design',fontsize=15,weight='bold',y=.985);f.savefig('BLUEPRINT.pdf',bbox_inches='tight');f.savefig('BLUEPRINT.svg',bbox_inches='tight');plt.close(f)
