"""Engineering concept drawing; no fabricated device or component qualification."""
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.colors import HexColor, white
from pathlib import Path
p=Path(__file__).resolve().parent/'blueprint_r05.pdf'; W,H=landscape(A4); c=canvas.Canvas(str(p),pagesize=(W,H));c.setTitle('IFQI R05 | 96-pass optical ring concept')
navy=HexColor('#142c44'); blue=HexColor('#086985'); gray=HexColor('#546776'); pale=HexColor('#eaf2f5'); red=HexColor('#a04c3a')
def txt(x,y,t,s=10,b=False,color=navy):
 c.setFillColor(color);c.setFont('Helvetica-Bold' if b else 'Helvetica',s);c.drawString(x,y,t)
def box(x,y,w,h,title,sub='',color=blue):
 c.setFillColor(pale);c.setStrokeColor(color);c.roundRect(x,y,w,h,5,fill=1,stroke=1);txt(x+8,y+h-15,title,10,True,color)
 if sub: txt(x+8,y+9,sub,8,False,gray)
def line(x1,y1,x2,y2,color=blue,w=1.6,arrow=False):
 import math
 c.setStrokeColor(color);c.setLineWidth(w);c.line(x1,y1,x2,y2)
 if arrow:
  t=math.atan2(y2-y1,x2-x1);c.line(x2,y2,x2-7*math.cos(t-.5),y2-7*math.sin(t-.5));c.line(x2,y2,x2-7*math.cos(t+.5),y2-7*math.sin(t+.5))
txt(32,H-39,'IFQI R05 / 96-pass optical interrogation ring',23,True);txt(32,H-58,'ENGINEERING CONCEPT  |  NOT FABRICATION-QUALIFIED  |  03 DEC 2026',9,True,gray);line(32,H-68,W-32,H-68,navy,.8)
# optical topology on left; shared polarization rotation and separated object branch
box(35,432,109,46,'Heralded photon','780 nm target')
box(167,432,111,46,'Inject / extract','timed optical switch')
line(144,455,167,455,arrow=True)
box(167,345,111,46,'EO rotation','96 programmed angles')
line(222,432,222,391,arrow=True)
box(167,264,111,46,'PBS split','H = ref / V = object')
line(222,345,222,310,arrow=True)
box(36,188,118,46,'Reference path','mode / phase trim')
box(291,188,121,46,'Sample station','imaged spot + stage',red)
line(182,264,95,234,arrow=True);line(263,264,351,234,arrow=True)
box(167,109,111,46,'PBS combine','recombine H and V')
line(95,188,181,155,arrow=True);line(351,188,264,155,arrow=True)
line(222,109,222,89);line(222,89,445,89);line(445,89,445,414);line(445,414,290,414);line(290,414,290,441);line(290,441,278,441,arrow=True)
box(310,432,117,46,'Readout / SNSPD','clear-null basis')
# extraction branch on diagram dashed
c.setDash(3,3);line(278,475,310,475,gray,1,True);c.setDash()
txt(289,490,'after 96 passes',8,False,gray)
txt(306,100,'L_opt = 3.0 m',8,False,gray);txt(36,68,'Solid-torus recirculation; two polarization modes, not a literal twisted strip.',8,False,gray)
# spec right
x=470;txt(x,480,'MODEL TARGETS & ACCEPTANCE LIMITS',12,True)
rows=[('Wavelength','780 nm (chosen)'),('Round-trip optical path','3.0 m / 10.01 ns'),('Sequence duration','~0.961 us + switching'),('Cycle count','96; angle CSV supplied'),('Intensity survival q','0.99499 to 0.99501'),('Detector registration d','>= 0.899'),('Round-trip loss nominal','0.02177 dB'),('Full step isometry error','<= 1e-5 in operator norm'),('Receiver amplitude error','<= 1e-4 in operator norm'),('Registered no-abs success','> 0.50249'),('Opaque absorption upper','< 0.015434'),('Clear false declaration','< 1.124e-6')]
for i,(a,b) in enumerate(rows):
 y=458-i*19
 if i%2==0: c.setFillColor(pale);c.rect(x-5,y-5,W-x-28,18,fill=1,stroke=0)
 txt(x,y,a,9,True);txt(x+155,y,b,9)
txt(x,210,'COMMISSIONING ORDER',11,True)
for i,t in enumerate(['1. Characterize injection/extraction and per-mode loss.','2. Measure clear-path phase, polarization and timing.','3. Replay the 96-angle sequence; calibrate clear-null readout.','4. Measure opaque absorption separately from apparatus loss.','5. Bound the complete instrument error, then test imaging.','6. Record dose, query slots, energy and detector false counts.']): txt(x,191-i*15,t,8.6)
txt(x,84,'No component vendor, actual loss, or full instrument bound is certified.',8,True,red)
line(32,48,W-32,48,navy,.8);txt(32,32,'Optical layout schematic, not to scale. The shaded blocks denote functional interfaces.',8,False,gray);txt(W-144,32,'R05 / SHEET 1 OF 1',8,True,gray)
c.showPage();c.save()
