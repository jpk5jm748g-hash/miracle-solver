from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor, white
from reportlab.lib.utils import simpleSplit
from pathlib import Path
p=Path(__file__).resolve().parent
c=canvas.Canvas(str(p/'addendum.pdf'),pagesize=A4); W,H=A4
navy=HexColor('#183650'); blue=HexColor('#356f9b'); gray=HexColor('#536674'); pale=HexColor('#edf3f6')
def title(n,t,sub):
 c.setFillColor(navy); c.rect(0,H-94,W,94,fill=1,stroke=0); c.setFillColor(white);c.setFont('Helvetica-Bold',15);c.drawString(36,H-38,t); c.setFont('Helvetica',10);c.drawString(36,H-58,sub)
 c.setFillColor(gray);c.setFont('Helvetica',8);c.drawString(36,26,'EI-DUAL R11 | 2026-12-12 KST | Engineering reference, not fabrication release');c.drawRightString(W-36,26,f'ADD-{n}')
def txt(x,y,s,size=10,b=False):
 c.setFillColor(navy);c.setFont('Helvetica-Bold' if b else 'Helvetica',size);c.drawString(x,y,s)
def para(x,y,s,width=510,size=10):
 c.setFillColor(gray);c.setFont('Helvetica',size)
 for line in simpleSplit(s,'Helvetica',size,width):c.drawString(x,y,line);y-=size+4
 return y
def block(x,y,w,h,lines):
 c.setFillColor(pale);c.setStrokeColor(blue);c.roundRect(x,y,w,h,5,fill=1,stroke=1)
 for i,s in enumerate(lines):txt(x+9,y+h-17-i*14,s,9,i==0)
def line(x1,y1,x2,y2):
 c.setStrokeColor(navy);c.setLineWidth(1);c.line(x1,y1,x2,y2)
# One-line system schematic, de-embedding and source protection.
title(1,'R11 | Protected four-terminal readout','Updated acceptance schematic; retain R10 60 x 20 um sample, GDS and stack')
txt(36, H-124,'A. AC path (17 Hz)',12,True)
block(36,640,105,65,['AC source','<=10 mV rms','hard ceiling']);block(171,640,110,65,['Series / monitor','100 kOhm +/-0.1%','calibrate complex I']);block(317,640,120,65,['Kelvin channel','Zs, 100 Ohm to','1 MOhm target']);line(141,672,171,672);line(281,672,317,672);line(437,672,512,672);txt(470,683,"return",8);txt(42,628,"common return",8)
block(317,529,120,57,['Differential sense','Rin >=10 GOhm','Cin <=30 pF']);line(340,640,340,586);line(415,640,415,586)
para(36,600,'I is total series current; V is the Kelvin voltage. Return labels denote the same reference. Verify no bypass and calibrate Rin/Cin.',270,9)
txt(36,500,'Complex correction:  Ys = I/V - Yin;  Zs = 1/Ys',11,True)
y=para(36,480,'Target relative errors of I and V <=1e-4 each; absolute Yin uncertainty <=1e-11 S. Under independent |Zs| <=1 MOhm and verified topology, relative impedance error <0.021073%.',520)
txt(36,y-18,'B. Gate path (independent DC)',12,True); y-=92
block(36,y,112,59,['Gate source','+/-2 V ceiling','ramp <=0.1 V/s']);block(177,y,110,59,['Series resistor','100 MOhm +/-1%','guard / calibrate']);block(317,y,120,59,['Gate load','Ctotal <=100 pF','steady leak <=100 pA']);line(148,y+30,177,y+30);line(287,y+30,317,y+30);line(437,y+30,512,y+30);line(512,y+30,512,y-18);line(512,y-18,92,y-18);line(92,y-18,92,y)
y=para(36,y-45,'Abort steady leakage at 100 pA after calibrated settling. The unloaded RC reference dwell is 0.202 s; actual slow traps and dielectric absorption can require longer. Gate stored energy <=0.2 nJ only for the stated lumped capacitance/voltage.',520)
y=para(36,y-16,'Static passive fault load power <=10.102 nW. Thermal transients, local heat capacity, breakdown and current paths require separate qualification. No live hardware or SPICE test performed.',520)
c.showPage()
title(2,'R11 | Release gates and attribution','Conditional engineering bounds and mandatory stop conditions')
txt(36,H-124,'Steady lumped thermal budget',12,True)
rows=[('AC load (resistor tolerance)','0.250251 nW max'),('Normal gate leakage','0.2 nW max'),('Passive resistive gate fault','10.102 nW max'),('All absorbed optical power','1 uW max (measured target)'),('Sample-to-bath conductance','21 uW/K min (measured target)'),('Normal steady rise','<0.047641 K'),('Resistive gate fault steady rise','<0.048112 K')]
y=H-147
for i,(a,b) in enumerate(rows):
 if i%2==0:c.setFillColor(pale);c.rect(36,y-6,W-72,22,fill=1,stroke=0)
 txt(43,y+1,a,10);txt(310,y+1,b,10,True);y-=25
y=para(36,y-8,'Bounds require actual total absorption and conductance over the temperature interval, no omitted heat sources, and a valid lumped steady model. Not a peak-temperature or safety certificate.',520)
txt(36,y-18,'Decision flow',12,True); y-=88
block(36,y,155,54,['Calibrate B, C, Y','Signed Q and O mapping','same frequency / footprint']);block(216,y,155,54,['Invert / error margin','Reject singular matrices','report coupled response']);block(396,y,163,54,['Attribution gate','Independent intervention','or validated microscopic model']);line(191,y+27,216,y+27);line(371,y+27,396,y+27)
y=para(36,y-24,'Full response, even invertible and identical at all frequencies, need not identify the electronic ground state after removal of g (R11 hidden-sector theorem). A missing intervention is UNRESOLVED, not an electronic or structural phase verdict.',520)
y=para(36,y-15,'Release blockers: vendor stage fit and ratings; foundry process/DRC; contacts; dielectric and thermal cycling; strain transfer; calibrated conjugate operators; optical/diffraction access; facility safety review.',520)
y=para(36,y-12,'R10 drawings remain the dimensional reference. No fabrication, commissioning, calibration or real-compound simulation has occurred. Retain data and error budgets for independent review.',520)
c.showPage();c.save()
