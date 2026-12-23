#!/usr/bin/env python3
"""Rebuild and audit the one-piece A4 cumulative PDF (Main+Supplement)."""
from pathlib import Path
import fitz,json
root=Path(__file__).resolve().parent.parent
parts=[('Main.pdf',0),('Supplement.pdf',None)]
D=fitz.open()
counts=[]
for nm,offset in parts:
    source=fitz.open(root/nm)
    counts.append(len(source))
    D.insert_pdf(source)
    source.close()
assert counts == [36,37],f'Unexpected page-count/design change: {counts}. Update the supplement first page counter if intentional.'
out=root/'FCI_AUTHORITY_R15_20261123.pdf'
D.save(out,garbage=4,deflate=True)
D.close()
joined=fitz.open(out)
assert len(joined)==73
pre=[]
for i,p in enumerate(joined):
    assert abs(p.rect.width-595.276)<1 and abs(p.rect.height-841.89)<1
    words=p.get_text('words')
    assert words
    assert not [w for w in words if w[0]<24 or w[2]>571 or w[1]<18 or w[3]>824],i
    lines=[t.strip() for t in p.get_text().splitlines() if t.strip()]
    assert lines[-1]==str(i+1),(i+1,lines[-4:])
    pre.append({'page':i+1,'A4_portrait':True,'continuous_printed_number':True,'text_within_safe_bounds':True})
(root/'results/R15_pdf_preflight.json').write_text(json.dumps(
 {'status':'PASS','main_pages':counts[0],'supplement_pages':counts[1],
  'authority_pages':len(joined),'pages':pre},indent=2)+'\n')
print('PASS authority 73 pages A4 portrait, continuous numbers and word bounds:',out)
