"""Generate R13 engineering reference drawings (NOT released for fabrication)."""
import json, math
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor, black, white
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from pathlib import Path
H=json.load(open('r13_hardware.json'));F=json.load(open('r13_field.json'));P=json.load(open('r13_protection.json'));T=json.load(open('r13_tia_compensation.json'))
W,Y=A4; c=canvas.Canvas('r13_blueprint.pdf',pagesize=A4);navy=HexColor('#173849');blue=HexColor('#286887');pale=HexColor('#edf4f7');gray=HexColor('#52616d');c.setTitle('R13 - Magnetic navigation reference instrument')
style=ParagraphStyle('p',fontName='Helvetica',fontSize=9.2,leading=13.1,textColor=navy)
def text(x,y,s,size=10,bold=False,col=navy):
 c.setFillColor(col);c.setFont('Helvetica-Bold' if bold else 'Helvetica',size);c.drawString(x,y,s)
def para(x,y,w,s):
 p=Paragraph(s,style);_,h=p.wrap(w,500);p.drawOn(c,x,y-h);return y-h

def box(x,y,w,h,s,fill=pale):
 c.setFillColor(fill);c.setStrokeColor(blue);c.roundRect(x,y,w,h,4,fill=1,stroke=1)
 lines=s.split('\n');top=y+h/2+(len(lines)-1)*5
 for j,l in enumerate(lines):
  c.setFont('Helvetica',8.5);c.setFillColor(navy);c.drawCentredString(x+w/2,top-j*11,l)
def line(x,y,a,b,arrow=False):
 c.setStrokeColor(gray);c.setLineWidth(1);c.line(x,y,a,b)
 if arrow:
  t=math.atan2(b-y,a-x);c.line(a,b,a-7*math.cos(t-.45),b-7*math.sin(t-.45));c.line(a,b,a-7*math.cos(t+.45),b-7*math.sin(t+.45))
def header(n,title,sub):
 c.setFillColor(navy);c.rect(0,Y-92,W,92,fill=1,stroke=0);text(37,Y-39,title,19,True,white);text(37,Y-61,sub,9,False,white)
 c.setStrokeColor(gray);c.line(37,45,W-37,45);text(37,29,'R13  |  12 Dec 2026 KST  |  engineering reference only',8,False,gray);text(W-116,29,f'SHEET {n} / 3',8,True,gray)
def table(x,y,widths,rows):
 total=sum(widths);rh=24
 for i,row in enumerate(rows):
  c.setFillColor(pale if i==0 else white);c.setStrokeColor(HexColor('#b9cbd4'));c.rect(x,y-(i+1)*rh,total,rh,fill=1,stroke=1)
  xx=x
  for val,w in zip(row,widths):text(xx+7,y-(i+1)*rh+8,str(val),8.8,i==0);xx+=w
 return y-len(rows)*rh
header(1,'Geomagnetic test bench','Drawing M-13  |  coil geometry, tolerance and harness acceptance  |  SI units')
text(37,718,'A. Orthogonal, concentric coil pairs',12,True)
# Diagram: projection and winding cross-section. The ellipses are symbolic, not scale.
c.setStrokeColor(blue);c.setLineWidth(1.6)
for a,b,col in [(109,39,'#286887'),(80,81,'#4d8a78'),(44,112,'#a7723b')]:
 c.setStrokeColor(HexColor(col));c.ellipse(185-a,573-b,185+a,573+b,stroke=1,fill=0)
c.setFillColor(navy);c.circle(185,573,5,fill=1,stroke=0);line(191,573,288,490,True);text(294,487,'Sample r = 10 mm',9)
text(43,451,'Projection, not to scale. Common sample origin.',8,False,gray)
# 10x10 turns cross section
text(363,694,'Winding pack',10,True)
for i in range(10):
 for j in range(10):
  c.setFillColor(HexColor('#c78b58'));c.setStrokeColor(HexColor('#7f5938'));c.circle(375+10*i,580+10*j,4.4,fill=1,stroke=1)
text(356,561,'0.65 mm pitch; 10 x 10',8.8);text(356,548,'Cu diameter 0.50 mm',8.8);text(356,535,'Insulation OD 0.60 mm',8.8)
y=table(37,424,[74,104,105,122,116],[['Axis','Radius (mm)','Spacing (mm)','Turns / coil','Pair tolerance'],*[[j,f'{r:.3f}',f'{s*1000:.3f}','100','50 / 2 um'] for j,r,s in zip('XYZ',[250,280,310],F['tuned_spacing_m'])]])
text(37,y-24,'B. Assembly / harness constraints',11,True)
para(37,y-35,521,'Turn centers are released as <b>r13_winding_centers.csv</b> (600 circular centerlines). Common radial/axial error per mirrored pair: 50 micrometers; differential mismatch: 2 micrometers. Global rigid tilt per axis: 0.1 degree maximum; common origin required. The harness must be inversion mirrored. Per axis: translated opposing lead length at most 2 m, separation at most 0.65 mm; remaining signed cut arcs and bridge length at most 0.30 m. Maintain 0.25 m separation from every point of the sample ball, including swept translations. Route outside the sample sphere; qualify actual transitions and supports. The quoted tolerances are acceptance targets, not measured fabrication accuracy.')
text(37,96,'Certified filament geometry with these tolerances: < 1.238 nT at 130 uT.',10,True)
text(37,78,'No native CAD/PCB release, conductor cross-section or installed magnetic survey.',8.5,False,gray)
c.showPage();header(2,'DC drive and protection','Drawing E-13  |  repeat for each axis  |  behavioral topology with candidate components')
text(37,718,'A. Precision current loop (low-side Kelvin sensing)',12,True)
for x,w,s in [(37,83,'AD5791\n+ reference'),(141,79,'OPA189\nerror stage'),(241,79,'OPA189\nPI network'),(341,90,'OPA548\nvoltage follower'),(452,106,'Coil pair R, L\n+ 1 ohm shunt')]:box(x,644,w,49,s)
for x,x2 in [(120,141),(220,241),(320,341),(431,452)]:line(x,668,x2,668,True)
line(505,644,505,607);line(505,607,180,607);line(180,607,180,644,True);text(244,613,'Kelvin sense; tau_s = 5 ... 40 us',8)
line(386,693,386,704);text(371,707,'+/-27 V',8)
text(37,577,'B. PI compensation and supply',11,True)
y=table(37,558,[55,80,88,86,104,108],[['Axis','Rin (kOhm)','Rf (kOhm)','Cf (nF)','Kp (V/A)','Ki (V/A/s)'],*[[a['axis'],'10',f"{a['Rf_ohm']/1000:g}",f"{a['Cf_F']*1e9:g}",f"{a['Kp']:.2f}",f"{a['Ki']:.1f}"] for a in H['rows']]])
para(37,y-11,521,'Use an inverting PI stage with a series Rf-Cf feedback path; preceding error polarity is sensed minus command. The net sign is negative feedback. Command span +/-0.500 V; 1 V/A sense scale. Actuator and sense poles must be fitted in the stated envelopes. Clamp the command voltage at +/-22 V; apply anti-windup and a 0.5 A/s slew limit. Precision sense, reference, isolation and physical stability require vendor and board tests.')
text(37,351,'C. Independent current / thermal trip and inductive-energy containment',11,True)
box(37,270,125,57,'Shunt comparator\n+/-0.52 A trip\nNTC / watchdog');box(197,270,132,57,'Latched disable\n+ output rail clamps\nmanual reset');box(364,270,194,57,'Rail sink / TVS + reservoir\n1500 uF nominal per rail\n1200 uF minimum');line(162,299,197,299,True);line(329,299,364,299,True)
para(37,252,521,f"Candidate rail tolerance +/-2%; worst initial magnitude 27.54 V. Declared passive inductance matrix stores at most {P['arbitrary_passive_mutual_energy_upper_J']*1000:.3f} mJ at trip. Ideal isolated dump into one minimum reservoir raises the rail to <b>{P['rail_after_dump_upper_V']:.3f} V</b>. This does not certify clamp voltage, fault interruption, ESR or semiconductor SOA. Use a hardware current limit and overtemperature interlock; demonstrate mean-coil thermal resistance <= 4 K/W and hotspot allowance <= 3.1 C at the tested trip envelope.")
text(37,110,'Maximum modeled slow-ramp voltage demand: 20.926 V.',10,True)
text(37,87,'Behavioral .cir files supplied; not run in a manufacturer SPICE simulator.',8.5,False,gray)
c.showPage();header(3,'Optical and RF interface','Drawing O-13  |  balanced endpoint detection, RF characterization, acceptance budget')
text(37,718,'A. Endpoint photodiode transimpedance (duplicate reference channel)',11,True)
# schematic symbol
line(50,640,185,640);c.setFillColor(navy);c.circle(185,640,2,fill=1,stroke=0);text(45,653,'Photodiode',8);text(45,626,'100 nW nominal',8)
# triangle amplifier
c.setStrokeColor(blue);c.setFillColor(pale);p=c.beginPath();p.moveTo(210,605);p.lineTo(210,671);p.lineTo(300,638);p.close();c.drawPath(p,fill=1,stroke=1);line(185,640,210,640);text(215,644,'-',10);text(215,615,'+',10);line(210,616,198,616);line(198,616,198,596);text(186,584,'0 V',8);text(232,634,'ADA4530',8);line(300,638,335,638);line(335,638,335,690);line(335,690,185,690);line(185,690,185,640);text(207,696,'10 MOhm || 15.9 pF',8.8)
# summing node capacitance
line(185,640,185,612);line(178,612,192,612);line(178,607,192,607);line(185,607,185,584);text(96,595,'150 pF C0G',8.8);text(96,581,'to quiet ground',8)
box(370,614,188,49,'ADC + reference ratio\nABBA, dark and sham blocks');line(335,638,370,638,True)
para(37,563,521,'Add 150 pF nominal compensation at the summing node (total modeled input capacitance 145-260 pF). Reference 1 kHz endpoint channel; a separate fast optical path is required for transient kinetics. Over the specified two-pole model envelope the analytical phase-margin lower bound exceeds 50 degrees. Vendor amplifier dynamics and board leakage remain unqualified.')
text(37,483,'B. RF branch (geomagnetic band only)',11,True)
box(37,416,133,45,'RF source + buffer\n<= 10 V peak');box(192,416,141,45,'50 ohm source\n+ 1 kohm damping');box(355,416,203,45,'60 mm loop pair\nRF pickup + transfer calibration');line(170,438,192,438,True);line(333,438,355,438,True)
para(37,405,521,'At 100 nT, 0.7-2.8 MHz, the declared lumped model needs at most 7.010 V source peak. A single coupled DC coil can contribute 1.143% secondary field in the sampled envelope. Distributed winding resonances and cross-axis coupling require a measured complex RF transfer matrix. A 100 MHz electron Larmor experiment needs approximately 3.57 mT, outside this geomagnetic stage.')
text(37,325,'C. Static field qualification budget (deterministic sum)',11,True)
labels=[('Winding geometry / tilt',H['field_budget_nT']['winding_and_axis_tilt']),('Mirrored harness / junctions',H['lead_total_nT']),('Center residual, all sources',1.5),('Ambient spatial residual',.5),('Frame / finite wire residual',.5),('Harness symmetry residual',.5)]
y=table(37,307,[398,123],[['Source','Limit (nT)'],*[[a,f'{v:.4f}'] for a,v in labels],['Total',f"{H['budget_total_nT']:.4f}"]]);
text(37,y-20,'8 nT is an acceptance requirement, not achieved field accuracy.',9.2,True)
text(37,76,'Reduced proxy only: guaranteed contrast lower bound under the stated budget.',8.5,False,gray)
c.showPage();c.save()
