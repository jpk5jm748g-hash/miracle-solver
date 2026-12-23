from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, white
p=Path(__file__).resolve().parent/'blueprint_r07.pdf'
c=canvas.Canvas(str(p),pagesize=(840,555));c.setTitle('IFQI R07: calibration and dose-control architecture')
navy=HexColor('#18354B');teal=HexColor('#126F77');grey=HexColor('#526475');pale=HexColor('#EAF3F4');line=HexColor('#B3C6CD')
def text(x,y,t,size=11,color=navy,font='Helvetica'):
    c.setFillColor(color);c.setFont(font,size);c.drawString(x,y,t)
def box(x,y,w,h,t,lines):
    c.setStrokeColor(line);c.setFillColor(pale);c.roundRect(x,y,w,h,6,stroke=1,fill=1)
    text(x+10,y+h-20,t,11,navy,'Helvetica-Bold')
    for i,s in enumerate(lines):text(x+10,y+h-39-14*i,s,10,grey)
def arrow(x,y,X,Y):
    import math
    c.setStrokeColor(teal);c.setLineWidth(1.6);c.line(x,y,X,Y);a=math.atan2(Y-y,X-x)
    c.line(X,Y,X-7*math.cos(a-.45),Y-7*math.sin(a-.45));c.line(X,Y,X-7*math.cos(a+.45),Y-7*math.sin(a+.45))
text(24,520,'IFQI / R07  |  Calibration and risk-control extension',22,navy,'Helvetica-Bold')
text(24,496,'Retain R05 optical ring and R06 acquisition logic. Selected requirements, not measured hardware.',11,grey)
box(24,375,184,92,'01  Source qualification',['780 nm; hard n <= 1','Verify accepted pulse cap','Mean tail alone insufficient'])
box(226,375,184,92,'02  Ring + sample',['96 cycles; R05 angle table','Calibrate pass loss / phase','Retain reset + memory logs'])
box(428,375,184,92,'03  Aperture receiver',['Reference / scattered field','Calibrate spatial crosstalk','Steered modes for 3D tests'])
box(630,375,186,92,'04  Acquisition controller',['R06: 3 hits or 28 shots','Record all clicks and losses','Abort if acceptance invalid'])
for x,X in [(208,226),(410,428),(612,630)]:arrow(x,421,X,421)
box(24,221,253,105,'A  Process-memory qualification',['Calibrate multi-time tester responses','Track reset / reversible excitation','Known process + bounded costs -> SDP','Optical marginals do not certify injury'])
box(293,221,253,105,'B  Exterior forward certificate',['Outgoing Maxwell residual <= tolerance','Finite aperture + reference errors','Only decode separated candidate balls','No arbitrary-shape guarantee'])
box(562,221,254,105,'C  Independent material ledger',['Bound absorption anywhere in sample','Injury instrument calibrated separately','Transient excitation and recovery','Track source / control work and time'])
arrow(318,375,150,326);arrow(519,375,420,326);arrow(724,375,688,326)
box(24,67,792,111,'D  Frame acceptance: mathematical risk targets only',['4096 pixels, hard 1-photon cap per accepted pulse; s >= 0.502429751, a <= 0.015634; clear-pixel c <= 0.0001.','99.9% dose-count guarantee: <= 458 photons (all opaque worst case), <= 130 if at most 888 opaque pixels.','With R06 image error bound, joint image/dose confidence >= 99.3478% only if all conditional limits hold.','No experimental hardware, injury threshold, optical bandwidth, measured energy or wall-clock certification.'])
arrow(150,221,150,178);arrow(420,221,420,178);arrow(688,221,688,178)
text(24,32,'DESIGN ONLY  |  Do not infer zero damage from zero final absorption. No fabrication or vendor qualification.',10,grey)
c.showPage();c.save()
