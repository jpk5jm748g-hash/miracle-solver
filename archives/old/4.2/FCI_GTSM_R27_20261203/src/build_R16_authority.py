#!/usr/bin/env python3
from pathlib import Path
import fitz,json
root=Path(__file__).resolve().parent.parent
out=root/'FCI_AUTHORITY_R16_20261124.pdf'
D=fitz.open();counts=[]
for name in ('Main.pdf','Supplement.pdf'):
    with fitz.open(root/name) as p:
        counts.append(len(p));D.insert_pdf(p)
assert counts==[40,43],counts
if out.exists():out.unlink()
D.save(out,garbage=4,deflate=True);D.close()
pre=[]
with fitz.open(out) as doc:
    for i,p in enumerate(doc):
        assert abs(p.rect.width-595.276)<1 and abs(p.rect.height-841.89)<1
        words=p.get_text('words');assert words
        bad=[w for w in words if w[0]<24 or w[2]>571 or w[1]<18 or w[3]>824]
        assert not bad,(i+1,bad[:5])
        lines=[t.strip() for t in p.get_text().splitlines() if t.strip()]
        assert lines[-1]==str(i+1),(i+1,lines[-4:])
        pre.append({'page':i+1,'A4_portrait':True,'continuous_printed_number':True,'text_within_safe_bounds':True})
(root/'results/R16_pdf_preflight.json').write_text(json.dumps({'status':'PASS','main_pages':counts[0],'supplement_pages':counts[1],'authority_pages':sum(counts),'pages':pre},indent=2)+'\n')
print('PASS 83-page A4 authority, continuous numbering and word bounds')
