"""Vector review sheet: validated model, decision gates and physical-release blocks.
No hardware operating setpoints or fabricated component ratings are added.
"""
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor, white
from pathlib import Path
root=Path(__file__).resolve().parents[1]
p=root/'figures/design_review_v14.pdf';w,h=A4;c=canvas.Canvas(str(p),pagesize=A4)
navy=HexColor('#19354b');gray=HexColor('#4c5d66');line=HexColor('#b4c7d2');light=HexColor('#f1f5f7')
c.setFillColor(navy);c.setFont('Helvetica-Bold',19);c.drawString(42,h-48,'MAC V14 | control architecture review')
c.setFont('Helvetica',10);c.setFillColor(gray);c.drawString(42,h-67,'Computational reference design only - not a fabrication or operating release')
def panel(y,title,lines):
 c.setFillColor(light);c.setStrokeColor(line);c.roundRect(42,y,511,92,6,stroke=1,fill=1);c.setFillColor(navy);c.setFont('Helvetica-Bold',12);c.drawString(54,y+72,title);c.setFillColor(gray);c.setFont('Helvetica',10)
 for j,t in enumerate(lines):c.drawString(54,y+51-15*j,t)
def arrow(y):
 c.setStrokeColor(navy);c.line(w/2,y,w/2,y-17);c.line(w/2,y-17,w/2-4,y-11);c.line(w/2,y-17,w/2+4,y-11)
panel(650,'A | Reference digital twin (unchanged geometry)', ['V13 toroidal geometry, photon/transport and protective recovery ledgers.', 'Exact static-field optimum: zero field in the one-sided reference model.', 'No acoustic benefit resolvable in the stipulated small-pressure response model.']);arrow(650)
panel(540,'B | Field-channel admission decision', ['Baseline is a computation, not a live chemistry instruction.', 'Separate magnetic, acoustic, temperature and photon-dose effects.', 'Admit control benefit only with matched data and uncertainty bounds.']);arrow(540)
panel(430,'C | Molecular handoff', ['Required: relaxed TS/IRC and Hessian; spin-orbit and hyperfine tensors;', 'state-resolved reaction, cage escape and recovery rates in the same mixture.', 'Unknown inputs must not be replaced by synthetic best-case values.']);arrow(430)
panel(320,'D | Plant handoff', ['Required: measured mixture properties and field/cavitation response;', 'validated separations, actual component ratings and qualified hazard review.', 'Retain independent protective inhibit and fault-state verification.']);arrow(320)
panel(210,'E | Certification and release gate', ['All yield losses, identities and residual reactant quantified jointly;', 'external power and thermal utilities included in the energy/exergy ledger.', 'No physical release until the evidence interfaces are closed.'])
c.setStrokeColor(line);c.line(42,171,553,171);c.setFillColor(navy);c.setFont('Helvetica-Bold',10);c.drawString(42,151,'V14 result: exact model optimality; physical closure remains OPEN.')
c.setFont('Helvetica',9);c.setFillColor(gray);c.drawString(42,134,'Read with the dimensioned V13 reference sheets and V14 verification ledger.')
c.drawString(42,119,'No new pressure, electrical, chemical or material safety rating is certified.')
c.drawString(42,42,'12 December 2026 (KST)  |  Revision 14  |  Review sheet 1 / 1')
c.save()
