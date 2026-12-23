from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, white
from pathlib import Path
p=Path(__file__).resolve().parent/'blueprint_r06.pdf'
c=canvas.Canvas(str(p),pagesize=(780,470)); c.setTitle('IFQI R06 acquisition control blueprint')
navy=HexColor('#15334D'); teal=HexColor('#126D73'); gray=HexColor('#486072'); pale=HexColor('#EAF3F4')
def text(x,y,t,size=12,color=navy,font='Helvetica'):
    c.setFillColor(color); c.setFont(font,size); c.drawString(x,y,t)
def box(x,y,w,h,title,lines):
    c.setStrokeColor(teal); c.setFillColor(pale); c.roundRect(x,y,w,h,7,fill=1,stroke=1)
    text(x+10,y+h-19,title,11,navy,'Helvetica-Bold')
    for i,line in enumerate(lines):text(x+10,y+h-36-14*i,line,10,gray)
def arrow(x,y,X,Y):
    import math
    c.setStrokeColor(teal); c.setLineWidth(1.5); c.line(x,y,X,Y); a=math.atan2(Y-y,X-x)
    c.line(X,Y,X-7*math.cos(a-.45),Y-7*math.sin(a-.45)); c.line(X,Y,X-7*math.cos(a+.45),Y-7*math.sin(a+.45))
text(24,437,'IFQI / R06   |   Sequential acquisition architecture',21,navy,'Helvetica-Bold')
text(24,415,'Supplement to the 96-pass R05 optical blueprint; interface and acceptance targets only.',11,gray)
box(24,311,171,76,'01  Herald + gate',['780 nm; qualify source','bad event <= 1e-4','bad-event mean n <= 2e-4'])
box(219,311,165,76,'02  Optical ring',['96 cycles; 3 m path','R05 angle CSV','calibrated loss + receiver'])
box(408,311,165,76,'03  Readout gate',['binary declaration','extra fault <= 1e-5','retain all non-clicks'])
box(597,311,159,76,'04  Counter',['increment trials R','increment hits H','declare opaque if H=3'])
for x,X in [(195,219),(384,408),(573,597)]:arrow(x,349,X,349)
box(597,184,159,88,'05  Stop / advance',['if H=3: opaque','else if R=28: clear','otherwise repeat pixel','store H, R, flags'])
arrow(676,311,676,272)
c.setStrokeColor(teal); c.line(597,225,109,225); arrow(109,225,109,311)
text(207,233,'repeat only if active; reset counters when pixel advances',10,gray)
box(24,65,353,108,'Resource ledger (per active shot)',['Sample count expectation <= 0.015634 (opaque)','Mean count per opaque pixel < 0.093351','All shots, heralds, time gates, losses and faults','Controller/source/stage energy and delays separate.'])
box(401,65,355,108,'Qualification and failure gates',['4096 pixels; union failure bound < 0.005522','Require conditional bounds after all prior exposures.','Abort on invalid calibration or sample-state change.','Do not infer nonabsorption or damage from a click.'])
text(24,39,'DESIGN ONLY  |  No vendor qualification, full-wave device simulation, fabrication or measured performance.',10,gray)
c.showPage(); c.save()
