from pathlib import Path
import numpy as np, json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; F=ROOT/'figures'; C=json.loads((D/'r09_bus_certificate.json').read_text()); d=np.loadtxt(D/'r09_bus_dynamics.csv',delimiter=',',skiprows=1)
fig,ax=plt.subplots(figsize=(7,3.4)); ax.plot(d[:,0],d[:,1],label='System');ax.plot(d[:,0],d[:,2],label='Memory');ax.plot(d[:,0],d[:,3],label='Bus');ax.set(xlabel='Time (ns)',ylabel='Occupation probability',ylim=(-.03,1.03));ax.grid(alpha=.18);ax.legend(ncol=3,loc='upper center');fig.tight_layout();fig.savefig(F/'r09_bus_dynamics.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(7,2.5)); r=[('R07',.9326985137,.991567850625),('R08',.9392174446321842,.9658642469729846),('R09',.9392174446321842,json.loads((D/'r09_dyson_certificate.json').read_text())['upper'])]
for i,(n,a,b) in enumerate(r):ax.plot([a*100,b*100],[i,i],'-o',lw=3);ax.text(b*100+.12,i,f'{b*100:.3f}',va='center',fontsize=9)
ax.set(yticks=range(3),yticklabels=[x[0] for x in r],xlabel='Certified full-class entanglement fidelity (%)',xlim=(92,100.5));ax.grid(axis='x',alpha=.2);fig.tight_layout();fig.savefig(F/'r09_exchange_bounds.pdf');plt.close(fig)
# A4 schematic: Maxwell capacitance network, linearized Josephson inductors.
p=ROOT/'design/r09_bus_blueprint.pdf'; c=canvas.Canvas(str(p),pagesize=A4);W,H=A4
ink=HexColor('#132d42'); accent=HexColor('#087f83'); muted=HexColor('#54616c'); c.setFillColor(ink);c.setFont('Helvetica-Bold',20);c.drawString(46,H-55,'R09  |  Symmetric exchange bus');c.setFont('Helvetica',10);c.setFillColor(muted);c.drawString(46,H-75,'Lumped-element design target • 60 ns recurrence • not a fabrication mask')
c.setStrokeColor(ink);c.setLineWidth(1.5)
# Nodes at y 570, ground 407, branch capacitor + inductor on each node.
y=566; gy=416; xs=[108,297,486]
def text(x,y,s,size=9,bold=False):c.setFillColor(ink);c.setFont('Helvetica-Bold' if bold else 'Helvetica',size);c.drawCentredString(x,y,s)
def cap_h(x1,x2,y,label):
 mid=(x1+x2)/2;c.line(x1,y,mid-5,y);c.line(mid+5,y,x2,y);c.line(mid-5,y-12,mid-5,y+12);c.line(mid+5,y-12,mid+5,y+12);text(mid,y+21,label)
def cap_v(x,y1,y2):
 mid=(y1+y2)/2;c.line(x,y1,x,mid+4);c.line(x,mid-4,x,y2);c.line(x-12,mid+4,x+12,mid+4);c.line(x-12,mid-4,x+12,mid-4)
def ind_v(x,y1,y2):
 c.line(x,y1,x,y1-20);start=y1-20;end=y2+20; step=(start-end)/5
 for i in range(5):c.arc(x-8,start-(i+1)*step,x+8,start-i*step,270,180)
 c.line(x,end,x,y2)
for x,name,f,cap,L in zip(xs,['S / transmon','B / LC bus','M / transmon'],['5.000 GHz',f"{C['bus_GHz']:.6f} GHz",'5.000 GHz'],[C['ground_caps_fF'][0],C['ground_caps_fF'][2],C['ground_caps_fF'][1]],['JJ (lin.)','8.916 nH','JJ (lin.)']):
 text(x,y+57,name,12,True);text(x,y+41,f,10);c.circle(x,y,3,fill=1);c.line(x-30,y,x+30,y);cap_v(x-30,y,gy);ind_v(x+30,y,gy);c.line(x-30,gy,x+30,gy);c.line(x,gy,x,gy-8);c.line(x-12,gy-8,x+12,gy-8);c.line(x-8,gy-12,x+8,gy-12);c.line(x-4,gy-16,x+4,gy-16);text(x-30,gy-32,f'{cap:.3f} fF',9);text(x+30,gy-32,L,9)
cap_h(xs[0]+30,xs[1]-30,y,f"{C['coupling_cap_fF']:.4f} fF");cap_h(xs[1]+30,xs[2]-30,y,f"{C['coupling_cap_fF']:.4f} fF")
c.setStrokeColor(accent);c.line(46,353,W-46,353);c.setFont('Helvetica-Bold',12);c.setFillColor(accent);c.drawString(46,333,'Parameter and verification ledger')
lines=[f"Transmon junctions: EJ/h = {C['E_J_GHz']:.6f} GHz; Ic = {C['Ic_nA']:.3f} nA.",f"Effective exchange: J = {C['J_MHz']:.6f} MHz; direct r = {C['direct_r_MHz']:.6f} MHz.",f"Commensuration: (m,k) = ({C['m']},{C['k']}); maximum ideal bus occupation = {100*C['RWA_bus_occupation_max_analytic']:.3f}%.","Initialization: bus and memory in vacuum; prepare arbitrary system qubit.","At 60 ns: apply virtual memory phase correction and verify with reference Bell test.","Acceptance: all rotating-frame entries within 10 kHz; T1 >= 50 us; Tphi >= 100 us.","External readout/parking/flux control not sized. Coupling capacitances are proposed lumped targets.","No EM field extraction, mask layout, cryogenic insertion loss, process or wall-energy verification."]
c.setFont('Helvetica',10);c.setFillColor(ink)
for i,s in enumerate(lines):c.drawString(46,306-22*i,s)
c.setFillColor(muted);c.setFont('Helvetica',9);c.drawString(46,55,'R09 • 12 December 2026 KST • source: r09_bus.py and r09_bus_linear.cir');c.save()
