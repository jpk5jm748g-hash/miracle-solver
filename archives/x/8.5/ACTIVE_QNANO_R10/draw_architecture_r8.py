#!/usr/bin/env python3
"""Vector engineering interface drawing; dimensions only where documented."""
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, white
from reportlab.lib.pagesizes import A4
from math import atan2, sin, cos, pi
c=canvas.Canvas('architecture_r8.pdf',pagesize=A4)
W,H=A4
ink=HexColor('#162B3A'); muted=HexColor('#4B6274'); teal=HexColor('#087E83'); blue=HexColor('#E9F2F5'); pale=HexColor('#F4F6F8'); amber=HexColor('#9B6321')
def text(x,y,s,size=10,bold=False,color=ink):
    c.setFillColor(color); c.setFont('Helvetica-Bold' if bold else 'Helvetica',size); c.drawString(x,y,s)
def center(x,y,s,size=10,bold=False,color=ink):
    c.setFillColor(color); c.setFont('Helvetica-Bold' if bold else 'Helvetica',size); c.drawCentredString(x,y,s)
def box(x,y,w,h,title,lines,fill=blue):
    c.setFillColor(fill); c.setStrokeColor(muted); c.roundRect(x,y,w,h,7,fill=1,stroke=1)
    center(x+w/2,y+h-17,title,11,True)
    for j,s in enumerate(lines):center(x+w/2,y+h-32-j*13,s,9,color=muted)
def arrow(x1,y1,x2,y2,dashed=False):
    c.setStrokeColor(teal); c.setFillColor(teal); c.setLineWidth(1.4); c.setDash(4,3) if dashed else c.setDash(); c.line(x1,y1,x2,y2); c.setDash()
    a=atan2(y2-y1,x2-x1); p=c.beginPath(); p.moveTo(x2,y2); p.lineTo(x2-7*cos(a-pi/6),y2-7*sin(a-pi/6)); p.lineTo(x2-7*cos(a+pi/6),y2-7*sin(a+pi/6)); p.close(); c.drawPath(p,fill=1,stroke=0)
def head(n,title,sub):
    c.setFillColor(teal); c.rect(0,H-9,W,9,stroke=0,fill=1); text(35,H-37,'ACTIVE QNANO  /  R8  /  ENGINEERING INTERFACES',10,True,teal); text(35,H-65,title,19,True); text(35,H-83,sub,10,color=muted)
    c.setStrokeColor(muted); c.line(35,38,W-35,38); text(35,24,'12 Dec 2026  |  proposed reduced-model design; not a fabrication mask',8,color=muted); text(W-50,24,str(n),8,color=muted)
head(1,'Matched spin-cavity port topology','Optical signal and independent certification boundaries')
box(36,639,154,75,'Source + dual rail',['QD / TFLN source','encoding and routing'])
box(220,639,154,75,'Access network',['Separate incident /','returning modes'])
box(404,639,154,75,'Balanced hybrid',['H: even / odd','power-normalized'])
arrow(190,676,220,676); arrow(374,676,404,676)
box(224,486,330,97,'Proposed spin-selective standing-wave cavity',['Physical ports: b1, b2; x = |b1|^2 + |b2|^2','Even mode couples; odd mode is dark','Intrinsic loss, emitter loss and Raman flags separate'])
arrow(465,639,465,583); arrow(495,583,495,639)
text(37,597,'logical rails',9,True,teal); text(37,580,'even = interaction',10); text(37,563,'odd = reference',10)
box(36,486,154,67,'Spin control',['H rotations; reset','joint bath certificate'],pale); arrow(190,519,224,519,True)
box(36,365,154,75,'Delay / storage',['Photon 1 retained','during photon 2 gate'])
box(220,365,154,75,'3 encounters',['CNOT - CZ - CNOT','spin uncomputation'])
box(404,365,154,75,'Output / readout',['Full temporal mode','loss flags retained'])
arrow(190,402,220,402); arrow(374,402,404,402); arrow(385,486,296,440)
text(36,331,'Port-only acceptance (chosen allocation, not measured)',11,True,teal)
for j,s in enumerate(['q = 1 - |<u,v>|^2; per-encounter half-diamond <= 2 sqrt(q).','Three encounters; allocate 0.002 total to port mismatch only.','Sufficient q <= 1/9,000,000; relative amplitude mismatch <= 1/3000.','Additional hybrid loss, phase drift, spin leakage and delay need certificates.']):text(36,309-j*19,s,10,color=ink)
text(36,207,'Interface status',11,True,teal)
for j,s in enumerate(['Exact: rank-one scattering and unitary port-basis reduction.','Proposed: physical standing-wave spin cell and direction-separated access.','Not established: actual multimode geometry, Maxwell fields or routing loss.']):text(36,185-j*19,s,10,color=ink)
c.showPage()
head(2,'QD-TFLN source and controls','Documented layer dimensions; lateral layout and thermal values are not certified')
# Separate cross-sections: GaAs overlaid straight section versus dedicated EO bend.
c.setFillColor(pale); c.setStrokeColor(muted); c.rect(35,488,525,230,fill=1,stroke=1)
center(165,698,'Emitter section',10,True); center(430,698,'EO bend section',10,True)
c.setStrokeColor(muted); c.setDash(3,3); c.line(297,506,297,688); c.setDash()
for X in [52,312]:
    c.setFillColor(HexColor('#CBD6DE')); c.rect(X,515,231,28,stroke=0,fill=1); center(X+115,524,'Oxide / support',9)
    c.setFillColor(HexColor('#90CFD0')); c.rect(X,543,231,42,stroke=0,fill=1); center(X+115,557,'300 nm X-cut TFLN',10,True)
c.setFillColor(HexColor('#45779A')); c.rect(102,585,132,27,stroke=0,fill=1); center(168,591,'180 nm GaAs',9,True,white)
c.setFillColor(HexColor('#E7A14E')); c.circle(168,604,3,stroke=0,fill=1)
c.setStrokeColor(muted); c.line(173,605,220,632); text(224,632,'QD',9,True)
center(167,662,'Local strain electrodes',9,True); center(167,649,'not drawn in this section',9,color=muted)
# HSQ and metal are illustrated only in the EO bend panel.
c.setFillColor(HexColor('#C8D2D9')); c.rect(385,585,84,34,stroke=0,fill=1); center(427,600,'HSQ',9,True); center(427,589,'800 nm',8)
c.setFillColor(HexColor('#B48A42')); c.rect(312,585,56,25,stroke=0,fill=1); c.rect(487,585,56,25,stroke=0,fill=1)
center(340,593,'metal',8,True,white); center(515,593,'metal',8,True,white)
c.setStrokeColor(teal); c.line(368,644,487,644); c.line(368,639,368,649); c.line(487,639,487,649); center(427,652,'5 micrometer gap',9,True,teal)
center(297,496,'Separate cross-sections; schematic only, not to scale',8,color=muted)
text(36,466,'Reported variant: Wang et al., npj Quantum Information 12, 143 (2026).',9,color=muted)
box(36,355,154,80,'Strain driver',['V_s: +/-200 V','DC sweep reference','dynamic model needed'])
box(220,355,154,80,'EO driver',['V_EO: +/-200 V','DC sweep reference','capacitance / loss TBD'])
box(404,355,154,80,'Calibration',['2 x 2 response matrix','reverse cross term','must be identified'])
arrow(190,395,220,395,True); arrow(374,395,404,395,True)
text(36,318,'Acceptance calculation (hypothetical calibrated response box)',11,True,teal)
for j,s in enumerate(['M [pm/V]: a=0.54..0.60, b=-0.10..0.10, c=0.08..0.10, d=1.87..1.91.','Guaranteed common shift: +/-103.329949 pm with recalibration and +/-200 V.','The selected intervals are design inputs, not experimental confidence intervals.']):text(36,296-j*18,s,9.5)
text(36,225,'Thermal / electrical boundary',11,True,teal)
for j,s in enumerate(['Declared example: E = 21.333 aJ / cycle, C = 1 pJ/K, G = 100 nW/K.','Impulse-model 1 mK peak cap: rate <= 4.637321 MHz (rounded).','Uniform scheduling is optimal for the reciprocal linear collocated model.','Actual driver, reset, detector and cold-stage cooling costs remain uncalibrated.']):text(36,203-j*18,s,9.5)
c.showPage(); c.save()
