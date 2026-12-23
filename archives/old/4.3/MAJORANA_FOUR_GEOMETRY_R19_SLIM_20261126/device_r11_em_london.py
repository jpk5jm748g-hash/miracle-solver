#!/usr/bin/env python3
"""Draw reproducible two-page A4 electromagnetic modeling schematic, not a manufacturing mask."""
from pathlib import Path
import json, math
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor, Color
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ROOT=Path(__file__).resolve().parent
R=json.loads((ROOT/'r11_results.json').read_text())
W,H=A4
pdfmetrics.registerFont(TTFont('Dv','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'))
pdfmetrics.registerFont(TTFont('DvB','/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'))
ink=HexColor('#14233A');navy=HexColor('#1A3559');cyan=HexColor('#2385B5');soft=HexColor('#E8F2F7');slate=HexColor('#4D5D70');rule=HexColor('#D4DEE8');orange=HexColor('#C7833F')
C=canvas.Canvas(str(ROOT/'device_r11_em_london.pdf'),pagesize=A4, pageCompression=1)
C.setTitle('R11: Maxwell-London gauge-covariant BdG modelling, 2-page A4 schematic')
C.setAuthor('Han Jae Jun, Chungnam National University')

def txt(x,y,s,size=9,color=ink,font='Dv',anchor='left'):
 C.setFillColor(color); C.setFont(font,size)
 if anchor=='center':C.drawCentredString(x,y,s)
 elif anchor=='right': C.drawRightString(x,y,s)
 else:C.drawString(x,y,s)
def line(x0,y0,x1,y1,col=rule,w=1):
 C.setStrokeColor(col);C.setLineWidth(w);C.line(x0,y0,x1,y1)
def arrow(x0,y0,x1,y1,col=cyan,w=2):
 line(x0,y0,x1,y1,col,w)
 a=math.atan2(y1-y0,x1-x0)
 tip=8
 C.setFillColor(col)
 path=C.beginPath();path.moveTo(x1,y1)
 for sg in (-1,1):
  th=a+math.pi+sg*.35
  path.lineTo(x1+tip*math.cos(th),y1+tip*math.sin(th))
 path.close();C.drawPath(path,fill=1,stroke=0)
def rect(x,y,w,h,color=soft,r=7):
 C.setFillColor(color);C.roundRect(x,y,w,h,r,stroke=0,fill=1)
def header(tag,title,desc):
 C.setFillColor(navy);C.rect(0,H-102,W,102,stroke=0,fill=1)
 txt(38,H-38,tag,9,HexColor('#BEDDEB'),'DvB')
 txt(38,H-66,title,18,HexColor('#FFFFFF'),'DvB')
 txt(38,H-87,desc,8,HexColor('#D6E6F2'))
 line(38,55,W-38,55,rule,.7)
 txt(38,38,'Han Jae Jun  |  Chungnam National University',8,slate)
 txt(W-38,38,'R11  /  2026-11-21 KST',8,slate,anchor='right')
def box_label(x,y,name,detail,w=150,h=52):
 C.setStrokeColor(rule); C.setFillColor(HexColor('#FFFFFF'))
 C.roundRect(x,y,w,h,6,stroke=1,fill=1)
 txt(x+12,y+h-20,name,10,navy,'DvB')
 txt(x+12,y+h-36,detail,7.5,slate)

# PAGE 1
header('DEVICE INTEGRATION  /  SCHEMATIC 01','3D Maxwell-London to BdG',
       'Gauge-covariant finite-model connection. Not a fabrication drawing or calibrated device.')
txt(38,715,'A. Discrete superconducting field domain',12,ink,'DvB')
rect(38,430,519,273,HexColor('#F7FAFC'))
# axonometric 3x3x3 lattice: show 54 links and 27 nodes
O=(125,510);vx=(48,0);vy=(22,21);vz=(0,48)
def xyz(i,j,k):return (O[0]+i*vx[0]+j*vy[0]+k*vz[0],O[1]+i*vx[1]+j*vy[1]+k*vz[1])
for k in range(3):
 for j in range(3):
  for i in range(3):
   x,y=xyz(i,j,k)
   for di,dj,dk in ((1,0,0),(0,1,0),(0,0,1)):
    if i+di<3 and j+dj<3 and k+dk<3:
     xx,yy=xyz(i+di,j+dj,k+dk);line(x,y,xx,yy,HexColor('#8CA6BA'),1.1)
for k in range(3):
 for j in range(3):
  for i in range(3):
   x,y=xyz(i,j,k);C.setFillColor(cyan if (k==2) else navy);C.circle(x,y,2.8,stroke=0,fill=1)
arrow(110,658,110,616,orange,2.3)
txt(98,669,'Bext',8,orange,'DvB')
# clear legend to right
box_label(378,621,'27 vertices','Fixed phase biases',w=156,h=54)
box_label(378,555,'54 oriented links','Peierls phase a_e',w=156,h=54)
box_label(378,489,'36 plaquettes','Curl C and flux b',w=156,h=54)
txt(53,451,'Exact incidence identity: C G = 0  (integer matrices)',8,navy,'DvB')
line(38,407,557,407,rule,1)
txt(38,386,'B. Physical handoff and gauge transformation',12,ink,'DvB')
box_label(38,309,'Parent London mesh','Minimize magnetic + kinetic energy',w=248,h=62)
box_label(309,309,'Spinful BdG graph','108 × 108, fixed singlet pairing',w=248,h=62)
arrow(285,340,307,340,cyan,1.4)
rect(38,241,519,49)
txt(51,269,'a -> a + G chi,   theta -> theta + chi',10,navy,'DvB')
txt(51,250,'H(a + G chi, theta + chi) = U_chi H(a, theta) U_chi†',8,slate)
txt(38,213,'C. Exact local certificates',12,ink,'DvB')
for idx,(label,val) in enumerate([
 ('London Hessian lower bound',f"{R['london']['Hessian_lower_bound_from_BdG']:.8f}"),
 ('Gauge BdG residual',f"{R['bdg']['gauge_H_op']:.2e}"),
 ('Field-change energy bound',f"{R['bdg']['guaranteed_delta_H_bound']:.8e}"),
 ('Self-consistent residual',f"{R['finite_temperature_current']['stationary_gradient_inf']:.2e}")]):
 y=184-idx*31
 line(38,y-8,557,y-8,rule,.5)
 txt(41,y,label,9,slate)
 txt(548,y,val,9,ink,'DvB','right')
C.showPage()
# PAGE 2
header('TOPOLOGY AND READOUT  /  SCHEMATIC 02','Solid torus and fluxoid sectors',
       'A separate thin-ring London benchmark. Fluxoid degeneracy is not Majorana evidence.')
txt(38,712,'A. Solid-torus loop and independent phase controls',12,ink,'DvB')
rect(38,459,519,239,HexColor('#F7FAFC'))
# ring as two concentric ellipses
C.setStrokeColor(navy);C.setLineWidth(13)
C.ellipse(76,527,327,649,stroke=1,fill=0)
C.setStrokeColor(cyan);C.setLineWidth(2.6)
C.ellipse(76,527,327,649,stroke=1,fill=0)
arrow(204,612,204,569,orange,2.1)
txt(224,603,'Applied flux',8,orange,'DvB')
txt(224,590,'through ring',8,orange)
# 4 phase terminals on closed ring
for name,x,y in [('T0',76,588),('T1',201,648),('T2',325,588),('T3',201,528)]:
 C.setFillColor(HexColor('#FFFFFF'));C.setStrokeColor(navy);C.circle(x,y,12,fill=1,stroke=1)
 txt(x,y-2,name,6,navy,'DvB','center')
box_label(368,603,'Phase bias','3 independent relative phases',w=166,h=58)
box_label(368,523,'Z2 seam','Channel-exchange closure',w=166,h=58)
txt(53,483,'Topology: S1 × D2; fluxoid n in Z; independent of cube-grid H1.',8,navy,'DvB')
line(38,441,557,441,rule,1)
txt(38,420,'B. Exact sector minimization',12,ink,'DvB')
rect(38,344,519,62)
txt(51,382,'Flux_n = (Lk * Flux_ext + Lg * n * Phi0) / (Lg + Lk)',9,navy,'DvB')
txt(51,360,'E_n = (n * Phi0 - Flux_ext)^2 / [2 * (Lg + Lk)]',9,navy)
txt(38,319,'C. Explicit model versus fabricated device',12,ink,'DvB')
rows=[
 ('3D London field + electron current','PROVED','Strict-convex finite mean-field model'),
 ('Finite BdG Peierls gap budget','PROVED','Bound is exact; decimals numerical'),
 ('T3 phase biases and Z2 seam','DEFINED','Independent terminal constraints needed'),
 ('Maxwell-London material parameters','NOT MEASURED','No calibrated penetration depth or B in tesla'),
 ('Parent vortex / phase-slip dynamics','NOT SOLVED','Not represented by fixed-phase London form'),
 ('Majorana vs local Andreev in real device','NOT CERTIFIED','Needs independent spectral and locality data')]
for j,(k,status,detail) in enumerate(rows):
 y=291-j*35
 line(38,y-13,557,y-13,rule,.45)
 txt(40,y+1,k,8.1,navy,'DvB')
 txt(545,y+1,status,7.8,orange if status.startswith('NOT') else cyan,'DvB','right')
 txt(40,y-10,detail,7,slate)
C.showPage();C.save()
print('2 A4 vector-design sheets generated')
