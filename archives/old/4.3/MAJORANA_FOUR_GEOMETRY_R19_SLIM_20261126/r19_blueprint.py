#!/usr/bin/env python3
"""A4 reference schematic for the R19 transverse and parallel-contact designs."""
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor,white
p=Path(__file__).with_name('device_r19_handoff.pdf');c=canvas.Canvas(str(p),pagesize=A4);W,H=A4
c.setTitle('R19 | Certified reference interfaces')
ink=HexColor('#183147');mut=HexColor('#50606b');teal=HexColor('#237d75');gold=HexColor('#dca858');line=HexColor('#c4d0d5');pale=HexColor('#edf5f4')
def txt(x,y,s,sz=10,b=False,col=ink):
 c.setFillColor(col);c.setFont('Helvetica-Bold' if b else 'Helvetica',sz);c.drawString(x,y,s)
def rule(y):
 c.setStrokeColor(line);c.setLineWidth(.7);c.line(38,y,W-38,y)
def panel(x,y,w,h,heading,body):
 c.setFillColor(pale);c.setStrokeColor(line);c.roundRect(x,y,w,h,5,fill=1,stroke=1)
 txt(x+10,y+h-17,heading,10,True)
 for j,t in enumerate(body):txt(x+10,y+h-33-13*j,t,9,False,mut)
def wire(x,y,w):
 c.setFillColor(gold);c.roundRect(x,y,w,20,5,fill=1,stroke=0)
 for x0 in [x,x+w-108]:
  c.setFillColor(teal);c.roundRect(x0,y,108,20,3,fill=1,stroke=0)

txt(38,H-40,'R19 | Certified reference interfaces',18,True)
txt(38,H-58,'26 NOV 2026 KST / SYNTHETIC DESIGN INPUTS / NOT FABRICATION CAD',8.5,False,mut);rule(H-70)
txt(38,750,'A  Transverse modes: explicit hard-wall reference',11,True)
c.setStrokeColor(ink);c.setFillColor(pale);c.rect(44,625,84,84,fill=1,stroke=1)
for xx,yy in [(65,646),(107,646),(65,688),(107,688)]:
 c.setFillColor(teal);c.circle(xx,yy,4,stroke=0,fill=1)
c.setStrokeColor(mut);c.line(44,615,128,615);c.line(44,611,44,619);c.line(128,611,128,619);txt(65,600,'100 nm',9)
panel(154,614,403,101,'Separable 3D cross section; same first axial band',[
 'Higher-mode kinetic offset > 4.33329 meV.',
 'High-block gap > 0.23 meV; low-high mixing <= 0.02 meV.',
 'Full reference bulk gap > 0.016 meV. Finite-mode Q = -1.',
 'Uniform fields retained; actual transverse SCF not derived.'])
rule(580);txt(38,561,'B  Parallel hopping contact and frozen-field finite wire',11,True)
wire(90,508,400);wire(90,456,400)
for xx in range(103,193,15):
 c.setStrokeColor(teal);c.setLineWidth(1);c.line(xx,476,xx,508)
txt(40,514,'Wire 1',9,True);txt(40,462,'Wire 2',9,True)
txt(211,493,'Aligned local contact: imaginary hopping i c',9,False,mut)
txt(211,481,'c = 0.005 meV; pulse = 0.20678 ns',9,False,mut)
txt(90,441,'Each wire: 400 cells / 4000 nm. Each endpoint patch: 120 cells / 1200 nm.',8.8,False,mut)
txt(90,428,'Isolated low-plane rank 2; |E| < 1.51 neV; other |E| > 40 micro-eV.',8.8,False,mut)
txt(90,415,'Certified patch weights > 0.9991. Restricted pulse norm error < 0.068.',8.8,False,mut)
rule(399);txt(38,382,'C  Explicit bath and spatially constrained alternative',11,True)
panel(38,270,251,97,'Finite-band fermionic reservoir',[
 'J = 0.2 meV; level coupling = 0.000115 meV.',
 'Exact tight-binding surface spectral measure.',
 'Uniform parity exponential error < 1.323e-6.',
 'One level; not a measured junction bath.'])
panel(304,270,253,97,'Spatial readout witness',[
 'Both Majorana patch traces > 0.9991.',
 'Specified local ABS far trace < 0.032874.',
 'Threshold 0.5; errors <= 0.45 per trace.',
 'Requires independent locality and gap bounds.'])
panel(38,159,519,88,'D  Remaining physical interfaces',[
 'Nonlinear 3D material and interface kernels, phase textures, UV and transverse SCF.',
 'Finite-end and junction SCF, physical gate trajectories, many-body leakage and bath.',
 'Independent environmental spectrum and constrained alternatives for a real sample.'])
txt(38,136,'Figure R19-D. Dimensions and certificates refer to the specified reference models only.',9,False,mut)
rule(52);txt(38,37,'R19 cumulative schematic | manuscript, source, verification data and STATUS',8,False,mut)
c.showPage();c.save()
