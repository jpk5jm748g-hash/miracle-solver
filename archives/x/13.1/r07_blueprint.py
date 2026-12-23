"""Editable logical layout; no fabricated dimensions or measured timings."""
from pathlib import Path
import json
P=Path(__file__).parent; x=json.loads((P/'r07_contact.json').read_text()); y=json.loads((P/'r07_wick.json').read_text())
W,H=900,560
s=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">','<rect width="900" height="560" fill="white"/>','<g font-family="sans-serif" fill="#142e44">','<text x="34" y="32" font-size="22" font-weight="bold">UQS R07 | Certified logical device blueprint</text>','<text x="34" y="59" font-size="14">A. Periodic point contact: 128 Fourier labels, one Strang step, 611 grid primitives</text>']
pts=[(70+125*(i%7),115+65*(i//7)) for i in range(14)]
for i in range(14):
 for j in range(i+1,14):
  if abs(i%7-j%7)+abs(i//7-j//7)==1:
   a,b=pts[i];c,d=pts[j];s.append(f'<path d="M{a} {b} L{c} {d}" stroke="#8196a8" stroke-width="2.1"/>')
inv={p:l for l,p in enumerate(x['placement'])}
for i,(a,b) in enumerate(pts):
 label=('D'+str(inv[i]) if inv[i]<7 else 'W'+str(inv[i]-7)) if i in inv else 'idle'; fill='#e0f0e9' if label.startswith('D') else '#eef1f8';s.append(f'<rect x="{a-32}" y="{b-20}" width="64" height="40" rx="6" fill="{fill}" stroke="#4a6e7e"/><text x="{a}" y="{b-3}" text-anchor="middle" font-size="11">P{i}</text><text x="{a}" y="{b+12}" text-anchor="middle" font-size="13" font-weight="bold">{label}</text>')
s.append('<text x="34" y="218" font-size="12">Seven data, six clean work, one restored idle site. Bidirectional CX edges. Gate depth 417.</text>')
s.append('<text x="34" y="242" font-size="12">Acceptance: ideal error 0.009127893 + 611 eta + other errors &lt;= 0.01.</text>')
s.append('<path d="M34 258 H866" stroke="#b5c3cd"/>')
s.append('<text x="34" y="283" font-size="14" font-weight="bold">B. Local Wick quartic finite-circle benchmark: one data qubit</text>')
s.append('<path d="M45 331 H852" stroke="#45677f" stroke-width="2"/>')
for a,w,label,sub in [(120,134,'Encode','vacuum / 4 bosons'),(290,106,'Rz(-bt/2)','kinetic + diagonal'),(430,106,'Rx(2at)','quartic coupling'),(570,106,'Rz(-bt/2)','kinetic + diagonal'),(740,148,'Decode','ideal Fock isometry')]:
 s.append(f'<rect x="{a-w/2}" y="309" width="{w}" height="44" rx="5" fill="#edf4f7" stroke="#45677f"/><text x="{a}" y="327" text-anchor="middle" font-size="12" font-weight="bold">{label}</text><text x="{a}" y="343" text-anchor="middle" font-size="10">{sub}</text>')
s.append('<text x="34" y="379" font-size="12">Input G = H0, E = 0.00001; coupling 0.01; t = 0.1. Encoder/reset/decoder not synthesized.</text>')
s.append('<path d="M34 397 H866" stroke="#b5c3cd"/>')
s.append('<text x="34" y="420" font-size="14" font-weight="bold">Four-geometry scope (not interchangeable)</text>')
items=[('Gaussian','Wick subtraction and heat-kernel UV test'),('T³','Prior 3D Fourier models; here S¹ only'),('Möbius','Prior twisted-ring Z₂ seam; not imposed here'),('Solid Torus','Prior ring transport; not a new equivalence')]
for i,(a,b) in enumerate(items):
 xx=35+(i%2)*425; yy=444+(i//2)*35;s.append(f'<text x="{xx}" y="{yy}" font-size="13" font-weight="bold">{a}</text><text x="{xx}" y="{yy+15}" font-size="11">{b}</text>')
s.append('<text x="34" y="538" font-size="11">Logical connectivity only. No substrate, pulse transfer, calibration, fabrication or physical energy claim.</text></g></svg>')
(P/'R07_LOGICAL_BLUEPRINT.svg').write_text('\n'.join(s)+'\n')
