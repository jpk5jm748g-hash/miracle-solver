"""R14 addendum drawing; original R13 three sheets are preserved, not re-released."""
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor,white
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from pypdf import PdfWriter
import json,math
from pathlib import Path
W,H=A4;navy=HexColor('#173849');blue=HexColor('#286887');gray=HexColor('#52616d');pale=HexColor('#edf4f7');c=canvas.Canvas('r14_blueprint_addendum.pdf',pagesize=A4);c.setTitle('R14 coupled-axis control and readout acceptance')
def text(x,y,s,size=10,bold=False,col=navy):
 c.setFillColor(col);c.setFont('Helvetica-Bold' if bold else 'Helvetica',size);c.drawString(x,y,s)
def para(x,y,w,s,sz=9.2):
 p=Paragraph(s,ParagraphStyle('s',fontName='Helvetica',fontSize=sz,leading=1.4*sz,textColor=navy));_,h=p.wrap(w,600);p.drawOn(c,x,y-h);return y-h
def box(x,y,w,h,lines):
 c.setFillColor(pale);c.setStrokeColor(blue);c.roundRect(x,y,w,h,4,stroke=1,fill=1);c.setFillColor(navy);c.setFont('Helvetica',8.5)
 for j,l in enumerate(lines):c.drawCentredString(x+w/2,y+h/2+(len(lines)-1)*5-j*11,l)
def line(x,y,x2,y2,arr=False):
 c.setStrokeColor(gray);c.setLineWidth(1);c.line(x,y,x2,y2)
 if arr:
  t=math.atan2(y2-y,x2-x);c.line(x2,y2,x2-7*math.cos(t-.45),y2-7*math.sin(t-.45));c.line(x2,y2,x2-7*math.cos(t+.45),y2-7*math.sin(t+.45))
c.setFillColor(navy);c.rect(0,H-92,W,92,fill=1,stroke=0);text(37,H-39,'Coupled drive and drift-rejecting readout',17,True,white);text(37,H-61,'Drawing E-14 / addendum to R13 sheets M-13, E-13, O-13',9,False,white)
text(37,718,'A. Three-axis reference control topology',12,True)
# Three channels to coupled coil matrix, explicitly separate feedback.
for i,ax in enumerate('XYZ'):
 y=660-i*54;box(37,y,91,40,[ax+' command','slew limit']);box(153,y,107,40,['PI + actuator',ax+' drive']);line(128,y+20,153,y+20,True);line(260,y+20,300,y+20,True);box(300,y,107,40,[ax+' winding','R + L coupling']);box(448,y,110,40,['Kelvin current',ax+' sensor']);line(407,y+20,448,y+20,True)
 line(503,y,503,y-6);line(503,y-6,207,y-6);line(207,y-6,207,y,True)
# Mutual term annotation outside signal arrows.
text(39,517,'Mutual L: symmetric positive definite; off-diagonal signs arbitrary.',9,True)
y=para(37,500,521,'R13 PI values and finite-pole envelopes remain unchanged. For the three-axis reference model the exact positive-real margins are 26.312, 29.268 and 32.271 ohms. Prescribed 0.5 A and 0.5 A/s slew bound: 20.974 V maximum including mutual inductance; use +/-22 V command clamp and independent +/-0.52 A trip. Saturated sampled ramps do not certify vendor SOA or nonlinear stability.')
text(37,y-24,'B. Balanced endpoint schedule (repeat and randomize block polarity)',11,True)
y-=65
for i,s in enumerate(['A','B','B','A']):
 x=37+i*132;box(x,y,120,36,[f'{s}  |  t = {i}h',('weight -1/2' if s=='A' else 'weight +1/2')]);
 if i<3:line(x+120,y+18,x+132,y+18,True)
y=para(37,y-12,521,'After each field update, allow settling before optical acquisition. ABBA cancels constant and linear common drift. Residual differential bias &lt;= M h^2 for curvature limit M. At h = 1 s and M = 0.1 nT/s^2, field-monitor differential bias &lt;= 0.1 nT. Use separate calibrated yield-unit drift and gain budgets. This is an acceptance requirement, not measured noise.')
text(37,y-24,'C. Qualification gates',11,True)
para(37,y-36,521,'1. Identify actual R, full L matrix, actuator/sensor transfer functions and inter-axis parasitics. 2. Test measured current, clamp response and heat dissipation. 3. Qualify the R13 static 8 nT budget and field/RF calibration. 4. Verify optical gain, leakage, drift and independent-observation assumptions. 5. For native biology, calibrate intervention selectivity and rescue, not merely behavior. Generic public ngspice regression passed; it did not use R14 components.')
c.setStrokeColor(gray);c.line(37,45,W-37,45);text(37,29,'R14 | 14 Dec 2026 KST | reference addendum, not fabrication release',8,False,gray);text(W-99,29,'SHEET A-14',8,True,gray);c.showPage();c.save()
w=PdfWriter();w.append('r13_blueprint.pdf');w.append('r14_blueprint_addendum.pdf');w.add_metadata({'/Title':'Quantum Magnetoreception R14 - engineering reference drawings'});w.write('r14_blueprint.pdf');w.close()
