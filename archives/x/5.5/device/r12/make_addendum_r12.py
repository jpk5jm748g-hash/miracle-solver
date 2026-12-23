from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor,white
import fitz
P=Path(__file__).resolve().parent
c=canvas.Canvas(str(P/'addendum_r12.pdf'),pagesize=A4)
W,H=A4; navy=HexColor('#172b43'); blue=HexColor('#286f99'); grey=HexColor('#556575'); pale=HexColor('#edf4f8')
def txt(x,y,t,size=10,bold=False,col=navy):
 c.setFillColor(col);c.setFont('Helvetica-Bold' if bold else 'Helvetica',size);c.drawString(x,y,t)
def line(x,y,u,v,col=navy):c.setStrokeColor(col);c.setLineWidth(1.3);c.line(x,y,u,v)
def rect(x,y,w,h,title,sub):
 c.setFillColor(pale);c.setStrokeColor(blue);c.roundRect(x,y,w,h,5,fill=1,stroke=1);txt(x+9,y+h-17,title,10,True);txt(x+9,y+10,sub,8.5)
def para(x,y,t,chars=86):
 import textwrap
 for l in textwrap.wrap(t,chars):txt(x,y,l,10);y-=15
 return y-8
def header(n,title,sub):
 txt(42,H-46,'EI-DUAL  /  ENGINEERING REFERENCE  /  R12',10,True,blue);line(42,H-59,W-42,H-59,blue);txt(42,H-87,title,17,True);txt(42,H-106,sub,9,col=grey)
 txt(42,31,'14 Dec 2026  |  KST  |  NOT RELEASED FOR FABRICATION OR OPERATION',8,True,grey);txt(W-79,31,f'{n} / 8',8,col=grey)
header(7,'Gate discharge and thermal boundary','Reference model only; geometry and pinout unchanged from R10/R11.')
rect(43,635,115,56,'Gate source','|Vs| <= 2 V');rect(190,635,130,56,'Remote limiter','Rg >= 99 MOhm');rect(359,635,188,56,'Downstream gate node','Cg <= 100 pF; passive Rf')
line(158,663,190,663);line(320,663,359,663);line(453,635,453,595);line(453,595,353,595);line(353,595,353,570)
rect(203,513,300,57,'Local effective thermal node','Cth >= 120 nJ/K; heat input Pf + Pother')
rect(43,513,134,57,'Other heat','Optical + transport');line(177,541,203,541)
line(353,513,353,486);rect(203,430,300,56,'Bath link','G >= 21 uW/K; measured over rise interval')
# thermal results table
for i,(lab,v) in enumerate([('Worst bounded transport + optical + gate forcing','0.048123882 K'),('Total gate + differential storage bound','0.200003 nJ'),('Minimum Cth to meet 0.05 K (model)','106.605 nJ/K'),('Reference Cth acceptance target','120 nJ/K'),('Uniform transient rise bound','0.049790574 K')]):
 y=392-i*25
 if i%2==0:c.setFillColor(pale);c.rect(42,y-6,W-84,23,fill=1,stroke=0)
 txt(50,y+1,lab,9);txt(386,y+1,v,9,True)
y=248
y=para(42,y,'The series gate resistor must be outside the thermal node. The bound assumes a passive lumped RC, a verified sinusoidal transport peak, a constant effective thermal capacitance and conductance, and bounded initial temperature.')
y=para(42,y,'Reject the single-node model if local dielectric discharge, spatial hotspots, nonresistive faults, overshoot or distributed thermal modes are unresolved. Mount heat capacity is not a substitute for local heat capacity.')
para(42,y,'See thermal_reference.cir and thermal_trace.py; the reference was evaluated analytically, not in SPICE. No hardware measurement was performed.')
c.showPage()
header(8,'Calibration and attribution release gates','Response rank and reciprocity cannot fix an unknown physical operator basis.')
rect(42,637,155,60,'Independent drive B','Electronic + lattice standards');rect(220,637,155,60,'Coupled specimen','Y = C chi B');rect(398,637,155,60,'Independent readout C','Signed displacement + phase')
line(197,666,220,666);line(375,666,398,666);line(297,637,297,610)
rect(140,551,315,59,'Calibrated susceptibility only','Reject unknown or singular operator conversion');line(297,551,297,530)
rect(140,470,315,60,'Independent intervention or model','Compare global constrained free energies');line(297,470,297,444)
rect(140,386,315,58,'Attribution sign test','Only for the calibrated intervention path')
y=350
for t in ['Anchor both physical operator bases independently. A congruence transform of chi and inverse transforms of B and C leave all measured Y unchanged, even with reciprocity.', 'Record absolute complex error, common footprint, signed structural displacement, phase, and optical/strain cross-coupling. Use open/short/load and zero-power references.', 'Use monotone free-energy integration only on a verified affine Hamiltonian path with a certified reference difference. Do not equate a gate or strain sweep with switching off microscopic g.', 'Open gates: material parameters and transport dynamics; physical calibration; vendor fit and process DRC; local thermal and dielectric qualification. Report UNRESOLVED until the relevant gates pass.']:
 y=para(42,y,t)
c.showPage();c.save()
doc=fitz.open(P.parent/'r11'/'blueprint_r11.pdf');new=fitz.open(P/'addendum_r12.pdf');doc.insert_pdf(new);doc.save(P/'blueprint_r12.pdf');doc.close();new.close()
