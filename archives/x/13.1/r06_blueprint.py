"""Vector logical connectivity drawings; no fabricated device geometry."""
import json
from pathlib import Path
P=Path(__file__).parent
x=json.loads((P/'r06_field_compile.json').read_text());y=json.loads((P/'r06_contact.json').read_text())
# SVG is editable, PDF included in paper via a separate LaTeX picture.
W,H=860,560
out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">','<rect width="860" height="560" fill="#ffffff"/>','<g font-family="sans-serif" fill="#172c40">','<text x="32" y="34" font-size="21" font-weight="bold">UQS R06 | Logical simulator connectivity</text>']
def panel(title,n,w,ini,labels,x0,y0,dx,dy):
    out.append(f'<text x="{x0}" y="{y0-25}" font-size="15" font-weight="bold">{title}</text>')
    pts=[(x0+25+dx*(i%w),y0+dy*(i//w)) for i in range(n)]
    for a in range(n):
        for b in range(a+1,n):
            if abs(a%w-b%w)+abs(a//w-b//w)==1:
                x1,y1=pts[a];x2,y2=pts[b];out.append(f'<path d="M{x1} {y1} L{x2} {y2}" stroke="#8b9eae" stroke-width="2"/>')
    inv={p:l for l,p in enumerate(ini)}
    for i,(a,b) in enumerate(pts):
        label=labels[inv[i]] if i in inv else 'idle';work=label.startswith('W') or label=='idle';fill='#edf1f7' if work else '#e1f0e8';stroke='#566c85' if work else '#247653'
        out.append(f'<rect x="{a-23}" y="{b-16}" width="46" height="32" rx="5" fill="{fill}" stroke="{stroke}"/>')
        out.append(f'<text x="{a}" y="{b-2}" text-anchor="middle" font-size="10">P{i}</text><text x="{a}" y="{b+10}" text-anchor="middle" font-size="11" font-weight="bold">{label}</text>')
panel('A. Energy-constrained field | 189 gates',10,5,x['economy']['logical_to_physical'],[f'D{i}' for i in range(10)],32,94,80,54)
panel('B. Full interaction and translation average | 18 sites',18,6,list(range(18)),[f'D{i}' for i in range(10)]+[f'W{i}' for i in range(8)],32,231,80,54)
panel('C. Periodic point contact | 14 sites (1 idle)',14,7,list(range(13)),[f'D{i}' for i in range(7)]+[f'W{i}' for i in range(6)],32,420,80,54)
out.append('<text x="32" y="532" font-size="12">D: data register   W: clean workspace   edges: bidirectional CX access. Logical schematic, not a fabricated layout.</text></g></svg>')
(P/'R06_LOGICAL_BLUEPRINT.svg').write_text('\n'.join(out)+'\n')
