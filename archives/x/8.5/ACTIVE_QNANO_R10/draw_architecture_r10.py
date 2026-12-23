#!/usr/bin/env python3
"""Vector engineering schematic; functional/reduced-model design, NOT a fabrication mask."""
from pathlib import Path
import json,math
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import landscape,A4
from reportlab.lib.colors import HexColor,white
P=Path(__file__).resolve().parent
W,H=landscape(A4); c=canvas.Canvas(str(P/'architecture_r10.pdf'),pagesize=(W,H))
c.setTitle('R10 bounded coherent temporal-mode sorter - engineering blueprint')
navy=HexColor('#142b44'); teal=HexColor('#126c70'); gray=HexColor('#546573'); pale=HexColor('#eef4f6'); edge=HexColor('#9aabb5'); amber=HexColor('#875b27')
def t(x,y,s,size=10,bold=False,col=navy):
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',size);c.setFillColor(col);c.drawString(x,y,s)
def line(x1,y1,x2,y2,col=teal,dash=None,arrow=False):
    c.setStrokeColor(col);c.setLineWidth(1.5);c.setDash(dash or []);c.line(x1,y1,x2,y2);c.setDash([])
    if arrow:
        a=math.atan2(y2-y1,x2-x1);l=7;line(x2,y2,x2-l*math.cos(a-.43),y2-l*math.sin(a-.43),col);line(x2,y2,x2-l*math.cos(a+.43),y2-l*math.sin(a+.43),col)
def box(x,y,w,h,head,sub=(),fill=pale):
    c.setFillColor(fill);c.setStrokeColor(edge);c.roundRect(x,y,w,h,6,stroke=1,fill=1)
    t(x+10,y+h-17,head,10,True)
    for i,s in enumerate(sub):t(x+10,y+h-32-i*12,s,8.5,False,gray)
def base(n,title,sub):
    c.setFillColor(white);c.rect(0,0,W,H,fill=1,stroke=0)
    t(32,H-35,'ACTIVE QNANO  /  R10  /  DESIGN RECORD',10,True,teal);t(32,H-64,title,21,True);t(32,H-83,sub,10,False,gray)
    line(32,H-96,W-32,H-96,edge);line(32,42,W-32,42,edge)
    t(32,25,'14 DEC 2026 KST  |  REDUCED-MODEL SCHEMATIC  |  NOT A GDS MASK OR FABRICATED DEVICE',8,False,gray);t(W-55,25,f'{n}/2',8,True,gray)
base(1,'Coherent capture, release and erasure routing','Single-excitation optical circuit; duplicate the retained rail with matched control and phase.')
# Signal line top row.
y=H-205
box(32,y,130,70,'Spin-active scatterer',('R9 reflection','Input temporal mode f'))
box(186,y,122,70,'Spatial sorter',('Balanced optical hybrid','Reject orthogonal rail'))
box(334,y,150,70,'Duplex optical switch',('Capture: incident port','Release: vacuum input'))
box(614,y,194,70,'Released logical photon',('Same calibrated sine mode','Known delay; unconditional'))
for x1,x2 in [(162,186),(308,334),(484,614)]:line(x1,y+35,x2,y+35,arrow=True)
# Coupler and ring below switch; route both directions.
box(334,y-110,150,62,'EO / MZI coupler',('Variable field amplitude','kappa(t) = beta^2 v(t)^2'))
line(394,y,394,y-48,arrow=True);line(428,y-48,428,y,arrow=True)
c.setStrokeColor(teal);c.setLineWidth(2.2);c.circle(560,y-82,37,stroke=1,fill=0)
line(484,y-82,523,y-82,arrow=True);t(535,y-85,'ring',10,True,teal);t(518,y-128,'Intrinsic loss lambda',8.5,False,gray)
# dumps and isolation.
box(186,y-110,122,62,'Loss / error flag',('Non-retained rail, tail','No postselection'),fill=white)
line(247,y,247,y-48,gray,arrow=True)
box(614,y-110,194,62,'Dump and reset',('Residual ring excitation','Reject all late radiation'),fill=white)
line(597,y-82,614,y-82,gray,arrow=True)
# Control wiring and explicit delay.
box(32,106,260,94,'Clocked controller',('1. Capture [0,T]; 2. isolate and route;', '3. Release reversed kappa [T+guard,2T+guard];','4. Dump/reset; certify added delay and thermal cost'))
box(334,106,226,94,'Regenerative driver (ideal model)',('Vmax = sqrt(K)/beta; C at actuator; R series','Voltage endpoints zero; recover capacitor energy','Measure gain, detuning and slew response'))
line(292,157,334,157,gray,[4,3],True);line(446,200,446,y-110,gray,[4,3],True)
box(614,106,194,94,'Acceptance interfaces',('Optical amplitude and phase','Coupling waveform / noise','Lifetime, switches, detector, heat'),fill=white)
line(560,157,614,157,gray,[4,3],True)
t(32,74,'Solid line: optical signal.   Dashed line: electrical/control signal.   Loss and reset are not erased from the energy ledger.',9,False,gray)
c.showPage()
base(2,'Finite-round-trip coupling prescription','Exact discrete beam-splitter model and a separate continuous-mode design screen.')
# top strip
box(32, H-188, 246,74,'Round-trip cell',('MZI mixing theta_j = arcsin(sqrt(r_j))','Internal survival ell; tau_rt = n_g L/c','Stroboscopic rate = -ln(1-r_j)/tau_rt'))
box(298,H-188,246,74,'Discrete certificate: 100 bins',('ell = 0.999999; r_j <= 0.5','p_capture >= 0.999843237936716898','p_capture-release >= 0.999686500447778281'))
box(564,H-188,244,74,'R9-compatible continuous sine',('K T = 100; lambda/K = 1e-6','p_capture = 149985/150004','3 encounters + R9 error <= 0.394924%'))
# graph exact controls from JSON; midpoint displays only
D=json.loads((P/'ring_sorter_certificate.json').read_text());rows=D['controls']
x0,y0,ww,hh=51,140,465,225
c.setStrokeColor(edge);c.setLineWidth(.8);c.rect(x0,y0,ww,hh,stroke=1,fill=0)
for k in range(6):
    val=k/10;yy=y0+val/.5*hh;line(x0,yy,x0+ww,yy,edge);t(x0-20,yy-3,f'{val:.1f}',8,False,gray)
for v in [1,20,40,60,80,100]:
    xx=x0+(v-1)/99*ww;t(xx-6,y0-16,str(v),8,False,gray)
pts=[(x0+(row['bin']-1)/99*ww,y0+float(row['coupling_interval'][0])/.5*hh) for row in rows]
c.setStrokeColor(teal);c.setLineWidth(2);p=c.beginPath();p.moveTo(*pts[0]);[p.lineTo(*z) for z in pts[1:]];c.drawPath(p)
t(x0,y0+hh+10,'Programmed power coupling r_j  |  exact rational 100-bin example',10,True);t(x0+ww/2-30,y0-33,'Time-bin index',9,False,gray)
# right specifications
box(545,266,263,99,'Dimensional screen at 910 nm',('Inherited a/(2 pi) = 100 MHz','Sorter K/(2 pi) = 10 GHz','lambda/(2 pi) = 10 kHz','Required intrinsic Q = 3.2944e10'),fill=white)
box(545,140,263,108,'Unresolved physical requirements',('Actual anisotropic stack and mode overlap','MZI extinction / relative optical phase','Control slew and parasitic drive power','Independent port isolation and low-noise reset','Full Maxwell + thermal validation'),fill=white)
t(32,78,'Discrete plot uses polynomial bin weights (not the R9 sine pulse). All geometry and material parameters require joint verification.',9,False,gray)
c.save()
