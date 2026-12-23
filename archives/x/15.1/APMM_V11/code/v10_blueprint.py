"""Generate vector engineering concept sheets. All lengths in mm unless indicated."""
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import landscape,A4
from reportlab.lib.colors import HexColor,white
from reportlab.lib.utils import ImageReader
import math
P=Path(__file__).resolve().parents[1]; W,H=landscape(A4); c=canvas.Canvas(str(P/'design/APMM_V10_BLUEPRINT.pdf'),pagesize=(W,H));c.setTitle('APMM V10 | Engineering design sheets');c.setAuthor('Jae Jun Han')
navy=HexColor('#142b42');blue=HexColor('#2263a4');teal=HexColor('#16817a');amber=HexColor('#b36c1d');gray=HexColor('#586a7b');pale=HexColor('#eef3f7');line=HexColor('#a6b4c2');red=HexColor('#b13b3b')
def txt(x,y,s,size=11,color=navy,bold=False):c.setFillColor(color);c.setFont('Helvetica-Bold' if bold else 'Helvetica',size);c.drawString(x,y,s)
def center(x,y,s,size=11,color=navy,bold=False):c.setFillColor(color);c.setFont('Helvetica-Bold' if bold else 'Helvetica',size);c.drawCentredString(x,y,s)
def rule(x,y,x2,y2,col=line,w=1):c.setStrokeColor(col);c.setLineWidth(w);c.line(x,y,x2,y2)
def box(x,y,w,h,title,sub='',col=blue):c.setFillColor(pale);c.setStrokeColor(col);c.setLineWidth(.9);c.roundRect(x,y,w,h,5,fill=1,stroke=1);center(x+w/2,y+h-17,title,11,col,True);center(x+w/2,y+10,sub,8.5,gray)
def arr(x,y,x2,y2,col=gray):rule(x,y,x2,y2,col,1.2);a=math.atan2(y2-y,x2-x);rule(x2,y2,x2-6*math.cos(a-.5),y2-6*math.sin(a-.5),col,1.2);rule(x2,y2,x2-6*math.cos(a+.5),y2-6*math.sin(a+.5),col,1.2)
def lines(x,y,ss,step=15,size=10,col=navy):
 for s in ss:txt(x,y,s,size,col);y-=step
def table(x,y,widths,head,rows,rowh=22):
 c.setFillColor(navy);c.rect(x,y-rowh,sum(widths),rowh,fill=1,stroke=0);p=x
 for w,h in zip(widths,head):txt(p+7,y-15,h,9,white,True);p+=w
 y-=rowh
 for n,row in enumerate(rows):
  c.setFillColor(pale if n%2==0 else white);c.rect(x,y-rowh,sum(widths),rowh,fill=1,stroke=0);p=x
  for w,h in zip(widths,row):txt(p+7,y-15,str(h),9);p+=w
  y-=rowh
 return y
def page(n,title,sub):
 c.setFillColor(navy);c.rect(0,H-65,W,65,fill=1,stroke=0);txt(34,H-25,'APMM / V10   ENGINEERING DESIGN',11,white,True);txt(34,H-46,title,21,white,True);txt(35,H-82,sub,10,gray);rule(34,35,W-34,35);txt(35,20,'7 DEC 2026 | Jae Jun Han | CONCEPT DESIGN - NOT RELEASED FOR FABRICATION',8,gray);txt(W-120,20,f'SHEET {n:02d} / 07',8,gray,True)
def finish():c.showPage()
page(1,'System architecture','Pilot H3+ chemistry route; preserve the direct H+ + H2 research lane separately.')
# three horizontal boxes top, then cryogenic etc
xx=[38,244,450,656]; y=418
for x,t,s in zip(xx,['H2 / para-H2','EI ion source','Mass selector','Injection optics'],['Purity / spin assay','Commercial module','m/z = 2','Energy / arrival assay']):box(x,y,154,60,t,s)
for a,b in zip(xx[:-1],xx[1:]):arr(a+154,y+30,b,y+30)
box(245,302,360,80,'RF REACTION / COOLING CELL','15 K | H2+ + H2 -> H3+ + H | He buffer gas',teal);arr(733,418,733,382);arr(733,382,605,342)
box(38,302,154,80,'Cold manifold','He + H2; calibrated density');arr(192,342,245,342)
box(38,192,154,66,'RF/DC controller','Phase + gates + interlocks');arr(192,225,245,325)
box(245,192,167,66,'Sacrificial assay','IR + mass / TOF',amber);box(438,192,167,66,'Product transfer','Qualified QND only',teal);arr(332,302,332,258);arr(521,302,521,258)
box(656,192,154,66,'Storage module','Separate RF/DC + vacuum');arr(605,225,656,225)
box(245,95,167,55,'Detector / reject','Consumed ion; no product',amber);arr(332,192,332,150)
lines(438,146,['Product gate remains CLOSED until state-preserving','readout and transport are qualified.','Gas purity, temperature, RF and vacuum faults inhibit load.'],17,10)
finish()
page(2,'Electrode mechanics','Cross section and elevation are dimensioned model geometry. Ports, supports and fits are not yet released.')
# cross section 26 pt/mm
cx,cy,s=222,303,27
c.setStrokeColor(gray);c.rect(cx-6*s,cy-6*s,12*s,12*s,fill=0,stroke=1)
for px,py,col,lab in [(1.61,0,blue,'A'),(-1.61,0,blue,'A'),(0,1.61,amber,'B'),(0,-1.61,amber,'B')]:
 c.setFillColor(col);c.circle(cx+px*s,cy+py*s,.86*s,stroke=0,fill=1);center(cx+px*s,cy+py*s-4,lab,11,white,True)
c.setStrokeColor(teal);c.setDash(3,3);c.circle(cx,cy,.75*s,stroke=1,fill=0);c.setDash();rule(cx,cy,cx+.75*s,cy,teal);center(cx,cy-17,'r0 0.75',9,teal,True)
center(cx,478,'A-A  |  transverse section',12,navy,True)
# axial elevation scale 17 pt/mm, show simplified enclosure
cx2,cy2,s2=614,303,17
c.setStrokeColor(gray);c.rect(cx2-10*s2,cy2-6*s2,20*s2,12*s2,fill=0,stroke=1)
for sg in [-1,1]:
 for a,b,col in [(-3.75,-2.125,teal),(-1.875,1.875,blue),(2.125,3.75,teal)]:
  c.setFillColor(col);c.rect(cx2+a*s2,cy2+(sg*1.61-.86)*s2,(b-a)*s2,1.72*s2,stroke=0,fill=1)
 for a in [-4.5,4.5]:
  c.setFillColor(amber);c.rect(cx2+(a-.25)*s2,cy2+(2.5 if sg>0 else -4.5)*s2,.5*s2,2*s2,fill=1,stroke=0)
rule(cx2-10*s2,cy2,cx2+10*s2,cy2,line,.7);center(cx2,478,'B-B  |  axial section',12,navy,True)
for z0,z1,lab,y in [(-3.75,3.75,'7.50 total',420),(-1.875,1.875,'3.75 center',181),(-4.5,4.5,'9.00 gate centers',158)]:
 a=cx2+z0*s2;b=cx2+z1*s2;rule(a,y,b,y,gray,.8);rule(a,y-4,a,y+4,gray);rule(b,y-4,b,y+4,gray);center((a+b)/2,y+6,lab,9)
lines(45,122,['Rod diameter 1.72; centers at +/-1.61.','End segments 1.625; two 0.25 gaps per rod.','Gate rings: ID 5, OD 9, thickness 0.5.'],17,10)
lines(445,122,['Blue/orange: RF phases; teal: DC-biased segments.','Grounded envelope: 12 x 12 x 20 (model).','Ceramic holders, fasteners and clearances to qualify.'],17,10)
finish()
page(3,'RF and fast DC gate circuit','Differential drive is electrode-referred. Notch and gate-step calculation use a lumped linear circuit.')
box(38,410,132,58,'30 MHz source','Amplitude / phase servo');box(200,410,170,58,'Balanced tank','L 0.938 uH / C 30 pF');box(410,410,166,58,'RF A / B buses','+/-52.50 V peak nominal');box(620,410,183,58,'Electrode nodes','+/-50 V peak target',teal)
for a,b in [(170,200),(370,410),(576,620)]:arr(a,439,b,439)
# single gate branch circuit diagram
x0=60;y=324
box(x0,270,122,52,'Fast isolated driver','0 / +5 / -2 V');rule(182,296,216,296,navy);c.setStrokeColor(navy);c.rect(216,289,44,14,fill=0,stroke=1);center(238,304,'410 ohm',9);rule(260,296,290,296,navy)
# parallel notch branches
rule(290,260,290,335,navy);rule(290,335,325,335,navy);rule(290,260,340,260,navy)
# inductor drawing
for n in range(5):c.setStrokeColor(navy);c.arc(325+n*14,327,339+n*14,343,0,180)
rule(395,335,430,335,navy);rule(430,260,430,335,navy);rule(340,246,340,274,navy);rule(348,246,348,274,navy);rule(348,260,430,260,navy)
center(360,350,'4.7 uH + 11.07 ohm',9);center(360,239,'5.988 pF trim',9);rule(430,296,570,296,navy);c.setFillColor(teal);c.circle(570,296,3,fill=1,stroke=0);txt(577,299,'Rod',10,teal,True)
rule(570,296,570,350,navy);rule(560,350,580,350,navy);rule(560,358,580,358,navy);rule(570,358,570,390,navy);center(610,366,'100 pF RF coupler',9)
rule(570,296,570,252,navy);rule(560,252,580,252,navy);rule(560,245,580,245,navy);rule(570,245,570,224,navy);rule(558,224,582,224,navy);rule(562,220,578,220,navy);rule(566,216,574,216,navy);txt(588,244,'5 pF node (assumed)',9)
lines(42,195,['8 fast gate branches; 4 center rods use slow DC return. Ring gates use separate drivers.','Loaded Q=80; RF tank loss 0.353 W; RF current 0.400 A rms (electrode-referred).','Fast branch: 146 ns 1% step settling, 17.53 mW RF loss per branch (included in Q budget).','At +/-2% tank capacitance error, unretuned amplitude ~53 V instead of 100 V.'],17,10)
box(42,62,350,45,'Required instrumentation','Network analyzer / differential pickup / automatic retuning',teal);box(420,62,384,45,'Release gate','Measure parasitics, transient RF phase and installed Q',amber)
finish()
page(4,'Field and gate verification','Numerical design checks, not validated finite-element or interval enclosures.')
c.drawImage(str(P/'design/field.png'),35,282,width=770,height=220,preserveAspectRatio=True,anchor='c',mask='auto')
c.drawImage(str(P/'design/gate.png'),35,62,width=395,height=215,preserveAspectRatio=True,anchor='c',mask='auto')
table(440,262,[140,105,105],['Quantity','H2+','H3+'],[['Mathieu q','0.4276','0.2850'],['Radial frequency','4.693 MHz','3.052 MHz'],['Axial frequency','615.3 kHz','502.4 kHz'],['Sampled barrier','2.081 eV','1.382 eV'],['200-period traces','64 / 64','64 / 64'],['Initial kinetic E','0.020 eV','0.425 eV']],23)
lines(442,95,['Release axis: +5 / -2 V; 1.226 us to z=3.75 mm.','Grid curvature varies 1.059 to 1.596 / mm^2.','No collision, port, switching or continuum certificate.'],14,9,gray)
finish()
page(5,'Gas, cooling and optical interfaces','All values are explicitly chosen design budgets; pressure and internal state need in-trap calibration.')
box(38,414,180,60,'H2 feed','n = 1e17 m^-3');box(246,414,180,60,'He cooling','n = 6e18 m^-3');box(454,414,180,60,'15 K cold cell','Effective pump 5 L/s');box(656,414,150,60,'Vacuum service','Differential stages')
rule(128,414,128,400,gray);rule(128,400,510,400,gray);arr(510,400,510,414);arr(426,444,454,444);arr(634,444,656,444)
table(38,370,[130,115,115,110],['Cold load','Budget','Gas p (Pa)','Flow (Pa m3/s)'],[['Wiring','20 mW','H2 2.07e-5','1.035e-7'],['Radiation','10 mW','He 1.24e-3','6.213e-6'],['Supports','15 mW','-','-'],['Optics','5 mW','-','-'],['Cold RF','2.22 mW','-','-'],['Gas enthalpy','0.302 mW','-','-'],['TOTAL','52.523 mW','-','-']],22)
lines(532,350,['Copper thermal link','40 mm2 x 20 mm','k >=100 W/m/K (assumed)','G = 0.2 W/K','Strap rise 0.263 K','Contact R <=4.52 K/W','Coldhead 14.5 K'],23,10)
rule(38,176,806,176);txt(38,156,'Gaussian optical diagnostic',12,teal,True);lines(38,137,['Para line 2726.22001 cm^-1; ortho 2725.89835 cm^-1.','IR near 3.668 um; waist 50 um; Rayleigh range 2.141 mm.','Nominal 1 mW gives peak intensity 255 kW/m2.','Line strength, saturation, micromotion and QND mapping not qualified.'],16,10)
lines(532,156,['Thermal design release gates:','Installed cryocooler capacity >=0.1 W','Check real contact R, gas load and RF heating.','No unmeasured 100% efficiency assertion.'],17,10)
finish()
page(6,'Control, diagnostics and manufacturing yield','The state-preserving readout path is an explicit research interface, not an established H3+ detector.')
c.drawImage(str(P/'design/kinetics.png'),35,245,width=450,height=250,preserveAspectRatio=True,anchor='c',mask='auto')
table(500,465,[165,132],['Kinetic example','Result'],[['Throughput optimum','18.138 ms hold'],['Target occupancy','64.2904%'],['Arrival rate','16.857 / s'],['Max occupancy','93.2400%'],['Hold at max','737.831 ms'],['Sensitivity corners','21.4-85.6%']],23)
lines(502,289,['Rates other than capture are scenario inputs.','No product acceptance or collection is included.'],15,9,gray)
rule(35,226,807,226)
# FSM boxes
for x,t,s in [(38,'LOAD','0 / +5 V'),(190,'HOLD','+5 / +5 V'),(342,'ASSAY','Destructive'),(494,'TRANSFER','QND gate'),(646,'FAULT','Safe state')]:box(x,141,132,60,t,s,amber if t in ['ASSAY','FAULT'] else teal)
for x in [170,322]:arr(x,171,x+20,171)
arr(322,135,494,135);rule(322,171,322,135,gray);rule(494,135,494,141,gray)
lines(38,114,['Mass TOF (0.5 m / 100 V model): H2+ 5.109 us; H3+ 6.258 us.','IR chemical probing / TOF consumes or perturbs assayed ions; this does not certify individual delivered products.','Product transfer blocked until both state-preserving measurement and retention are calibrated.','Zero observed failures: 2,995,731 independent representative assays for a 1e-6 upper error at 95% confidence.'],17,10)
finish()
page(7,'Parallel panel and acceptance matrix','Pilot one cell first; 4 x 4 panel is an architectural layout, not a demonstrated production line.')
# panel square
x0,y0,s=48,214,3.0;c.setStrokeColor(gray);c.rect(x0,y0,80*s,80*s,fill=0,stroke=1)
for i in range(4):
 for j in range(4):
  x=x0+(10+20*i)*s;y=y0+(10+20*j)*s;c.setFillColor(pale);c.setStrokeColor(teal);c.rect(x-18,y-18,36,36,fill=1,stroke=1);center(x,y-3,f'{j*4+i+1:02}',9,teal,True)
center(x0+120,y0+252,'80 x 80 mm / 20 mm pitch',11,navy,True)
table(315,466,[126,125,116,118],['Cells','Arrivals / s','Wall power W','J / arrival'],[['1','16.86','53.33','3.164'],['16','269.7','103.3','0.383'],['64','1078.9','263.3','0.244'],['1024','17261.9','3463.0','0.201']],25)
lines(318,326,['Assumes unchanged single-cell kinetics and shared 50 W service.','RF supply efficiency 50%; cryocooler COP 0.02 assumed.','No gas, interconnect, QND or storage scaling validation.'],17,10)
table(315,267,[112,373],['Release gate','Required verification'],[['G1 mechanical','Boundary-fit mesh, charging, supports, alignment'],['G2 electrical','Installed S-parameters, phase, fault and thermal test'],['G3 capture','Time-dependent 3D gas collisions, injection / extraction'],['G4 chemistry','State-resolved formation and relaxation rates'],['G5 product','Non-destructive state and storage/transfer survival'],['G6 scale','Measured crosstalk, calibrated energy and throughput']],22)
lines(48,180,['T3 indexes periodic interior cells only.','Physical panel has open boundaries.','Solid torus: annular gate / manifold.','Mobius: exchange-sign bundle, not a','literal twisted mechanical electrode.'],17,9)
finish();c.save()
