#!/usr/bin/env python3
"""A4 reference-model design sheet, not fabrication instructions."""
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor, white
p=Path(__file__).with_name('device_r18_reference.pdf');c=canvas.Canvas(str(p),pagesize=A4);W,H=A4
c.setTitle('R18 common-family model and interface certificate')
navy=HexColor('#183147');teal=HexColor('#237d75');gray=HexColor('#50606b');pale=HexColor('#eaf3f1');line=HexColor('#c4d0d5')
def text(x,y,s,sz=10,bold=False,col=navy):
 c.setFillColor(col);c.setFont('Helvetica-Bold' if bold else 'Helvetica',sz);c.drawString(x,y,s)
def box(x,y,w,h,heading,body):
 c.setFillColor(pale);c.setStrokeColor(line);c.roundRect(x,y,w,h,6,fill=1,stroke=1)
 text(x+10,y+h-18,heading,10,True)
 for j,t in enumerate(body):text(x+10,y+h-34-13*j,t,9,False,gray)
def arrow(x,y,X,Y):
 c.setStrokeColor(teal);c.setLineWidth(1.4);c.line(x,y,X,Y);c.line(X,Y,X-4,Y+7);c.line(X,Y,X+4,Y+7)
text(38,H-40,'R18 | Common-family Majorana certificate',17,True)
text(38,H-58,'REFERENCE MODEL / 25 NOV 2026 KST / NOT A FABRICATION DRAWING',9,False,gray)
c.setStrokeColor(line);c.line(38,H-70,W-38,H-70)
box(38,674,519,80,'1  Uniform source-free saddle functional',['Wire + flat parent per cell; fixed cutoff K = 0.02 nm^-1, beta = 20 meV^-1.','Hartree K_H = 1e-6 meV; pairing g = 0.8913 meV; phase stiffness L = 1000 meV.','Unique positive minimum: 0.32 < d < 0.36 meV; z = 0; |v| <= 2e-6 meV.'])
arrow(297,674,297,654)
box(38,574,519,80,'2  Same bulk and hard-wall wire',['8 x 8 Bloch block; all lattice spacings 0 < a <= 10 nm; class D Q = -1.','Reference gap > 38.9 micro-eV; self-consistent bulk gap > 18.898 micro-eV.','Half-line edge parity protected; finite device uses uniform fields frozen at the ends.'])
arrow(297,574,297,554)
text(38,535,'3  Finite boundary, readout and engineered local couplers',11,True)
# schematic wire
for x,lab in [(48,'L contact'),(477,'R contact')]:
 c.setFillColor(navy);c.roundRect(x,477,70,34,4,fill=1,stroke=0);text(x+8,490,lab,9,True,white)
c.setFillColor(HexColor('#e3b86d'));c.roundRect(118,484,359,20,6,fill=1,stroke=0)
c.setFillColor(teal);c.roundRect(122,478,108,32,4,fill=1,stroke=0);c.roundRect(365,478,108,32,4,fill=1,stroke=0)
text(130,490,'left patch',9,True,white);text(374,490,'right patch',9,True,white)
text(38,457,'4 um wire; 1200 nm end patches; numerical mode weight per patch = 0.9993518.',9,False,gray)
text(38,443,'Computed G_LL(0) = 1.9999869 e^2/h. No standalone zero-bias identification.',9,False,gray)
box(38,339,519,83,'4  Control and bath interface',['Three-copy low-mode plane: C-real dyads define engineered local BdG couplers.','Finite support produces an explicit truncation error; a real gate need not implement these dyads.','Parity-even fermionic ancilla collisions give the stipulated GKSL poisoning law.'])
arrow(297,339,297,319)
box(38,217,519,102,'5  Validation boundary: still required before device certification',['Calibrated 3D Poisson / Maxwell-London / BCS continuum and transverse reduction.','Unrestricted original R13 phase/branch selection; local self-consistent end fields.','Certified physical junction controls, environmental spectral data, constrained alternatives.','Reference parameters and engineered reservoir rates are not measured sample values.'])
text(38,194,'Figure R18-D. Logical model handoff, numerical reference geometry and unresolved physical interfaces.',9,False,gray)
c.setStrokeColor(line);c.line(38,52,W-38,52);text(38,37,'R18 cumulative schematic | see manuscript, STATUS and reproducible certificate',8,False,gray)
c.showPage();c.save()
