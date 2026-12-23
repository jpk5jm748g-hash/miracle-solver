#!/usr/bin/env python3
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, white
from reportlab.lib.pagesizes import A4
from math import atan2, sin, cos, pi
c=canvas.Canvas('architecture_r9.pdf',pagesize=A4)
W,H=A4
ink=HexColor('#162B3A'); muted=HexColor('#4B6274'); teal=HexColor('#087E83'); blue=HexColor('#E9F2F5'); pale=HexColor('#F4F6F8'); amber=HexColor('#9B6321')
def text(x,y,s,size=10,bold=False,color=ink):
    c.setFillColor(color); c.setFont('Helvetica-Bold' if bold else 'Helvetica',size); c.drawString(x,y,s)
def center(x,y,s,size=10,bold=False,color=ink):
    c.setFillColor(color); c.setFont('Helvetica-Bold' if bold else 'Helvetica',size); c.drawCentredString(x,y,s)
def box(x,y,w,h,title,lines,fill=blue):
    c.setFillColor(fill); c.setStrokeColor(muted); c.roundRect(x,y,w,h,6,fill=1,stroke=1)
    center(x+w/2,y+h-17,title,10,True)
    for j,s in enumerate(lines): center(x+w/2,y+h-32-j*12,s,8.5,color=muted)
def arrow(x1,y1,x2,y2,dashed=False):
    c.setStrokeColor(teal); c.setFillColor(teal); c.setLineWidth(1.2); c.setDash(4,3) if dashed else c.setDash(); c.line(x1,y1,x2,y2); c.setDash()
    a=atan2(y2-y1,x2-x1); p=c.beginPath(); p.moveTo(x2,y2); p.lineTo(x2-6*cos(a-pi/6),y2-6*sin(a-pi/6)); p.lineTo(x2-6*cos(a+pi/6),y2-6*sin(a+pi/6)); p.close(); c.drawPath(p,fill=1,stroke=0)
def head(n,title,sub):
    c.setFillColor(teal); c.rect(0,H-9,W,9,stroke=0,fill=1); text(35,H-37,'ACTIVE QNANO  /  R9  /  ENGINEERING INTERFACES',10,True,teal); text(35,H-65,title,19,True); text(35,H-83,sub,10,color=muted)
    c.setStrokeColor(muted); c.line(35,38,W-35,38); text(35,24,'13 Dec 2026  |  nominal design interfaces; not a fabrication mask',8,color=muted); text(W-50,24,str(n),8,color=muted)
head(1,'Erasure-aware quantum optical gate','Coherent mode selection with unconditional failure accounting')
box(36,663,158,69,'Single-photon input',['Dual rail / spin code','Compact sine envelope'])
box(219,663,158,69,'Spatial hybrid',['Power-normalized u, v','Calibrate mismatch q'])
box(402,663,158,69,'Spin cavity',['Bright / dark response','Tune external decay x'])
arrow(194,697,219,697); arrow(377,697,402,697)
box(402,542,158,77,'Return access',['Direction separated','No uncontrolled reflection','Calibrated reference plane'])
box(219,542,158,77,'Coherent mode sorter',['Spatial u + temporal f','Keep target mode only','No logical-state readout'])
box(36,542,158,77,'Unconditional output',['Logical success channel','Orthogonal failure flag','No postselection'])
arrow(481,663,481,619); arrow(402,580,377,580); arrow(219,580,194,580)
box(36,426,158,73,'Loss / error flag',['Rejected spatial modes','Rejected temporal modes','Intrinsic bath emissions'],pale)
box(219,426,158,73,'Classical controller',['Port / frequency calibration','Drive and spin rotations','Energy / temperature ledger'],pale)
box(402,426,158,73,'In-code spin leakage',['Raman / coherent flips','Joint dilation residual','Not an erasure by default'],pale)
arrow(115,542,115,499); arrow(298,499,298,542,True); arrow(481,542,481,499,True)
text(36,394,'Exact model design screen',11,True,teal)
for j,s in enumerate(['Three encounters: 1% total channel-error target (chosen engineering budget).',
 'Ideal port-only erasure: q <= 0.0001666944537 for 0.002 total port allocation.',
 'Joint box: q <= 1e-5, external decay tolerance +/-1%, a = gamma = 1.',
 'g = 2000, nominal x = 4000, compact normalized sine pulse T = 1.',
 'Three-encounter bound <= 0.003189499; remaining budget >= 0.006810501.',
 'All rate inputs synthetic. Sorter, reset, real bath and routing remain unverified.']): text(36,373-j*19,s,9.6)
text(36,229,'What must be measured or computed next',11,True,teal)
for j,s in enumerate(['Complex spin-resolved scattering and port modes at calibrated planes.',
 'Coherent temporal-mode sorting efficiency, leakage and memory.',
 'Joint bath dynamics, driver power, energy recovery and cryogenic heat.']):text(36,208-j*19,s,9.5)
c.showPage()
head(2,'Passive coupler diagnostic cell','Exploratory 3D Meep geometry, not the spin-active gate or calibrated splitter')
# top view with dimensions, not to scale
c.setStrokeColor(muted); c.setFillColor(pale); c.rect(36,472,524,246,fill=1,stroke=1)
text(49,697,'Top view / x propagation',10,True)
c.setFillColor(HexColor('#9FCFD1'))
for y in [548,611]: c.rect(66,y,464,24,stroke=0,fill=1)
for x in [66,530]:
    c.setFillColor(HexColor('#CBD6DE')); c.rect(x-12,520,12,150,stroke=0,fill=1)
c.setStrokeColor(teal); c.setLineWidth(1.1); c.setDash(4,3)
for x in [154,450]: c.line(x,524,x,662)
c.setDash(); center(154,678,'localized source',8.5,True); center(450,678,'mode / flux monitor',8.5,True)
center(298,591,'edge gap = 0.25 um',9,True)
arrow(173,654,430,654)
center(298,638,'uniform coupled strips',9)
center(298,499,'Nominal separation 0.70 um; x reference separation = L + 2 um',9)
text(36,448,'Cross-section / assumed isotropic materials',11,True,teal)
c.setFillColor(HexColor('#E3E9EE')); c.rect(36,293,524,133,stroke=0,fill=1)
for x in [171,358]:
    c.setFillColor(HexColor('#6CAEB0')); c.rect(x,336,69,44,stroke=0,fill=1)
    center(x+34.5,352,'n=2.20',9,True)
center(298,306,'uniform background n=1.45',9)
center(298,405,'width 0.45 um; thickness 0.30 um',9,True)
text(36,267,'Solver interfaces',11,True,teal)
for j,s in enumerate(['lambda = 0.91 um; L = 5 um, lead = 2 um each, PML = 1 um.',
 'Cell = 11 x 6 x 4.8 um; initial mesh 32 pixels/um; monitor whole plane.',
 'Use separate half-plane fluxes and supermode coefficients as diagnostics only.',
 'Need independent port calibration, mesh/PML/time convergence and residual bounds.',
 'The cell omits anisotropy, electrodes, GaAs emitter, sorter and spin response.',
 'meep_hybrid_test.py is supplied as UNEXECUTED exploratory input.']):text(36,246-j*19,s,9.4)
c.showPage();c.save()
