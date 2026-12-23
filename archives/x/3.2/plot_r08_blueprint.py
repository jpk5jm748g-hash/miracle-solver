"""Normalized circuit-level recorder architecture, vector PDF (not a fabrication drawing)."""
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, Color, white
from reportlab.lib.pagesizes import landscape,A4
p=Path(__file__).with_name('blueprint_r08.pdf'); W,H=landscape(A4); c=canvas.Canvas(str(p),pagesize=(W,H));c.setTitle('QTUR R08 | finite-temperature recorder blueprint');
navy=HexColor('#17354A');teal=HexColor('#087E83');gold=HexColor('#A65D19');muted=HexColor('#526570');light=HexColor('#EAF4F3');gray=HexColor('#EDF1F4');dark=HexColor('#172D3B')
def text(x,y,t,sz=10,b=False,col=dark):c.setFillColor(col);c.setFont('Helvetica-Bold' if b else 'Helvetica',sz);c.drawString(x,y,t)
def box(x,y,w,h,title,lines,fill=gray,stroke=navy):
    c.setFillColor(fill);c.setStrokeColor(stroke);c.setLineWidth(1);c.roundRect(x,y,w,h,6,fill=1,stroke=1);text(x+10,y+h-18,title,11,True,stroke)
    for i,l in enumerate(lines):text(x+10,y+h-35-13*i,l,9,False)
def arrow(x,y,X,Y,col=teal):
    import math
    c.setStrokeColor(col);c.setFillColor(col);c.setLineWidth(1.4);c.line(x,y,X,Y);a=math.atan2(Y-y,X-x);pa=c.beginPath();pa.moveTo(X,Y);pa.lineTo(X-7*math.cos(a-.48),Y-7*math.sin(a-.48));pa.lineTo(X-7*math.cos(a+.48),Y-7*math.sin(a+.48));pa.close();c.drawPath(pa,fill=1,stroke=0)
text(28,H-34,'QTUR R08  /  FINITE-TEMPERATURE RECORDER',21,True,navy);text(29,H-52,'Normalized logical / Hamiltonian blueprint  |  13 December 2026 KST  |  Not fabricated',10,False,muted)
c.setStrokeColor(navy);c.line(28,H-62,W-28,H-62)
# Rows: working circuit, record bank, external resources
box(29,373,172,118,'01  Working pair',['Hot gap 2 E0; cold gap E0','Exchange x = 1.52993388','Thermal contact y = 3.47462078','M, B: exact 4-state kernel'])
box(232,373,177,118,'02  Marking register',['Trit: q = (1-2e,e,e)','e = 0.00649536','Partial refresh w = 0.00884199','Dephase before copying'],light,teal)
box(442,373,176,118,'03  Copy gate',['Controlled add modulo 3','Control cap 10 / tu','Write time 2 pi / 30 tu','No pure blank assumed'],light,teal)
box(650,373,163,118,'04  Record bank',['101 reusable trits','u = 0.00657266','Gap Er = 0.10023208 E0','Independent mixed blanks'],light,teal)
for X,Y in [(201,232),(409,442),(618,650)]:arrow(X,432,Y,432)
box(29,222,172,99,'Hot / cold contacts',['Fresh thermal cells supplied','Heat and correlations retained','Two internal buffer banks'],gray,navy)
box(232,222,177,99,'Memory heat port',['Qm = 0.03961866 E0/cycle','Partial SWAP + regeneration','External Gibbs carriers'],gray,navy)
box(442,222,176,99,'External readout port',['K0 ... K100 (noisy labels)','G = D^-1 F D^-T','Sum G(Kn-1, Kn)'],gray,navy)
box(650,222,163,99,'Parallel reset',['101 matched Gibbs cells','5 / tu cap per channel','Block reset time pi / 10 tu'],gray,navy)
arrow(115,321,115,373,navy);arrow(320,373,320,321,navy);arrow(733,373,733,321,navy);arrow(650,390,618,310,teal);text(599,349,"Read first",8,True,teal)
text(29,199,'Block schedule / resource ledger',12,True,navy)
# block ledger horizontally
box(29,94,251,88,'101 cycles + copy + reset',['Block duration 631.13348369 tu','Net work 15.93693769 E0','Recorder heat 0.04002422 E0/copy'],HexColor('#F6F8FA'),navy)
box(294,94,244,88,'Certified model point',['Precision 16.00115217','Net power 0.02525129485 E0/tu','At target 0.02: margin 3.31426801 E0'],light,teal)
box(552,94,261,88,'Unmodeled physical ports',['Clock / readout / export / startup','Waux + 0.02 taux <= 3.31426801','No claim of free or autonomous control'],HexColor('#FFF4E5'),gold)
text(29,70,'Four-geometry mapping',10,True,navy)
text(29,54,'Gaussian: covariance transport   |   T3: three control phases   |   Mobius: reversed records   |   Solid Torus: cyclic resource ledger',9,False,muted)
text(29,30,'All energies in E0, times in tu. Independent thermal partners are consumed; external reservoirs are not restored for free.',8.5,False,muted)
c.showPage();c.save()
