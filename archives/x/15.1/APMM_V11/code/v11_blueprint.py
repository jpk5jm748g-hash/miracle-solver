"""Vector concept drawing source; no machining release."""
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor,white
from pathlib import Path
from math import sin,cos,pi
P=Path(__file__).resolve().parents[1];out=P/'design/v11/APMM_V11_BLUEPRINT.pdf';c=canvas.Canvas(str(out),pagesize=A4);c.setTitle('APMM V11 | Isolation and qualification concept drawings'); W,H=A4
ink=HexColor('#142638'); teal=HexColor('#147C7E');muted=HexColor('#526677'); pale=HexColor('#E8F2F3'); grey=HexColor('#F1F4F6'); red=HexColor('#A04138')
def txt(x,y,s,sz=10,b=False,color=ink):
 c.setFillColor(color);c.setFont('Helvetica-Bold' if b else 'Helvetica',sz);c.drawString(x,y,s)
def line(x,y,X,Y,col=muted):c.setStrokeColor(col);c.setLineWidth(1);c.line(x,y,X,Y)
def arrow(x,y,X,Y):
 line(x,y,X,Y,teal);a=__import__('math').atan2(Y-y,X-x)
 for d in (-.55,.55):line(X,Y,X-7*cos(a+d),Y-7*sin(a+d),teal)
def block(x,y,w,h,title,sub=(),active=False):
 c.setFillColor(pale if active else grey);c.setStrokeColor(teal if active else muted);c.roundRect(x,y,w,h,5,stroke=1,fill=1);txt(x+10,y+h-18,title,10,True)
 for i,t in enumerate(sub):txt(x+10,y+h-34-13*i,t,8.5)
def header(n,title,sub):
 c.setFillColor(ink);c.rect(0,H-82,W,82,fill=1,stroke=0);txt(34,H-30,'APMM / V11    ENGINEERING CONCEPT',10,True,white);txt(34,H-55,title,19,True,white);txt(34,H-99,sub,9,False,muted)
 line(34,47,W-34,47);txt(34,32,'13 DEC 2026 (KST) | NOT FOR FABRICATION | Numerical design reference',8,False,red);txt(W-68,32,f'{n}/4',8,True)
def note(x,y,lines):
 for i,t in enumerate(lines):txt(x,y-13*i,t,9,False,muted)
header(1,'Separated manufacturing zones','Ion path and qualification interfaces; retain V10 electrode geometry as baseline.')
block(55,650,485,60,'Qualified feed / mass selection',('H2+ input; source state and arrival distribution must be characterized.',))
arrow(297,650,297,628);block(55,547,485,78,'A. Reaction and buffer-gas cooling',('30 MHz nominal RF, 100 V differential; 15 K reaction environment.','He density 6e18 m^-3; H2 density 1e17 m^-3 (model inputs).'),True)
arrow(297,547,297,525);block(55,452,485,70,'Differential isolation and ion transfer',('Separate gas conductance and electrical continuity contracts.','No unity transfer assumption; gate acceptance needs calibration.'))
arrow(297,452,297,430);block(55,341,485,86,'B. Low-collision quantum qualification',('Independent RF/DC, H3+ plus candidate 9Be+ logic ion.','Motional cooling, state-dependent force, qualified quantum instrument.'),True)
arrow(297,341,297,316);block(55,238,485,75,'C. Guarded storage and release',('Fresh non-destructive state qualification and transfer/storage verification.','Invalid, expired or sacrificial assay record blocks product delivery.'))
block(55,116,225,67,'Sacrificial diagnostics',('IR reaction spectroscopy / TOF','No delivery from this branch.'))
block(315,116,225,67,'Safety supervisor',('Interlocks and fault latch','Independent of yield optimizer.'))
arrow(135,341,135,184);arrow(430,184,430,238)
note(55,93,['Functional drawing only: isolation hardware, actual ports and holder tolerances remain open.']);c.showPage()
header(2,'Quantum qualification cell','Two-ion harmonic reference; logic ion is a mass/charge candidate, not a demonstrated H3+ readout.')
# longitudinal diagram
c.setStrokeColor(muted);c.setFillColor(grey);c.rect(55,620,485,24,fill=1,stroke=1);c.rect(55,490,485,24,fill=1,stroke=1)
for x in [130,230,360,460]:line(x,620,x,644);line(x,490,x,514)
line(75,567,520,567);c.setFillColor(teal);c.circle(235,567,12,fill=1,stroke=0);c.setFillColor(HexColor('#526677'));c.circle(359,567,12,fill=1,stroke=0)
txt(205,588,'H3+',11,True);txt(340,588,'9Be+',11,True);line(235,547,359,547);line(235,542,235,552);line(359,542,359,552);txt(248,530,'20.97 um (model)',10)
arrow(235,675,235,582);txt(155,692,'State-dependent force',10,True,teal);arrow(359,447,359,552);txt(342,432,'Logic laser / fluorescence',9,True)
block(55,319,485,83,'Mode targets',('Axial: 338.466 kHz, 748.017 kHz.  Full linear RF: 972.703 kHz, 3.030165 MHz.','At 15 K, mean axial occupations are about 9.23e5 and 4.18e5.','Target nbar <= 0.01: effective mode temperatures <= 3.52 and 7.78 uK.'))
block(55,208,485,91,'Ideal discrimination requirement',('100 us coherent drive: alpha separation >= 3.52551 for error <= 1e-6.','State-force differences: 3.02e-22 N or 1.68e-22 N (ideal selected mode).','No actual H3+ line, logic transition, mode cooling or detector fidelity certified.'),True)
block(55,100,485,88,'Isolation contract',('100 us, He collision probability <= 1e-4: nB <= 1.238e15 m^-3.','At nA=6e18 m^-3, nB/nA <= 2.063e-4 in equal-temperature model.','Conductance limit depends on pumping speed and calibrated port model.'))
c.showPage()
header(3,'RF network and tolerances','Lumped circuit and 2-D circular-electrode reference; not installed parasitic or 3-D tolerance certification.')
# circuit diagram using functional components and interconnections
block(55,638,145,64,'RF bus +/-',('30 MHz','52.50 V peak nominal'))
block(231,638,145,64,'Coupling Cc',('100 pF','Node gain 0.95237'))
block(407,638,135,64,'Electrode node',('50 V peak target','Cn = 5 pF'))
arrow(200,668,231,668);arrow(376,668,407,668)
block(55,536,145,64,'Gate driver',('Rd = 410 ohm','Separate DC control'))
block(231,536,145,64,'Parallel notch',('L = 4.7 uH','Cb = 5.988 pF'))
arrow(200,568,231,568);line(376,568,475,568);arrow(475,568,475,638)
block(55,426,487,79,'Sampled component variations (64 corners)',('Nominal 1% step envelope: 146.90 ns; corner maximum: 192.36 ns.','RF transfer: 0.93341 to 0.97048. Bias loss: 11.95 to 48.70 mW per branch.','Actual RF and DC calibration, thermal rating and closed-loop tuning required.'))
# 2d rod geometry scaled, center
cx,cy=185,245;scale=17; c.setStrokeColor(muted);c.circle(cx,cy,6*scale,stroke=1,fill=0)
for i in range(4):
 a=i*pi/2;x=cx+1.61*scale*cos(a);y=cy+1.61*scale*sin(a);c.setFillColor(pale if i%2==0 else grey);c.setStrokeColor(teal);c.circle(x,y,.86*scale,fill=1,stroke=1);txt(x-7,y-3,'+' if i%2==0 else '-',12,True)
line(cx-8,cy,cx+8,cy);line(cx,cy-8,cx,cy+8)
txt(305,315,'2-D transverse check',11,True)
note(305,293,['Circular rods: radius 0.86 mm.','Centres at 1.61 mm.','Nominal curvature: 1.78286 /mm^2.','Sampled +/-10 um geometry cases:','1.68658 to 1.88725 /mm^2.','One-rod RF null shift <= 4.20 um.','Round shield is a reference only.'])
note(55,91,['No 3-D finite-length or dielectric/holder/port claim. Retain V10 drawings and revised release ledger.']);c.showPage()
header(4,'Neutral atom assembly branch','Separate optical-tweezer concept; no claim of atom-by-atom neutral H2 hardware.')
block(55,650,230,60,'Individual atom A',('Gaussian trap / ground-state cooling',),True);block(310,650,230,60,'Individual atom B',('Gaussian trap / ground-state cooling',),True)
arrow(170,650,170,629);arrow(425,650,425,629);line(170,629,425,629);arrow(297,629,297,605)
block(55,530,485,74,'Merge and associate',('Species-specific collision and bound-state coupling.','NaCs / RbCs are demonstrated literature benchmarks; not APMM hardware.'))
arrow(297,530,297,505);block(55,427,485,75,'Coherent transfer to target state',('Three-level dark/bright Markov-sink reference, synthetic drive parameters.','Exact matrix exponential; no direct counterdiabatic actuator assumed.'),True)
arrow(297,427,297,401);block(55,326,485,72,'Independent state verification and storage',('Calibrated state-selective measurement and retention.','Reject product unless all identity and survival requirements are satisfied.'))
block(55,189,485,106,'Executed model reference',('Omega / 2pi = 1 MHz; Gamma / 2pi = 5 MHz (not species fit).','1 ms nominal target probability = 99.2189%.','Sampled drive +/-20%, detuning +/-0.1 Omega: min = 98.7832%.','Original all-particle strong-field H2 synthesis remains open.'))
note(55,135,['Concept design only; the actual laser line strengths, traps, chemistry and loss rates are not known','for the requested universal platform. Prior ion route and neutral-H2 research are retained.']);c.showPage();c.save()
