#!/usr/bin/env python3
"""Merge and validate current A4 sources, with continuous pagination."""
from pathlib import Path
import fitz,json
root=Path(__file__).resolve().parent.parent
out=root/'FCI_AUTHORITY_R23_20261129.pdf'
d=fitz.open();cnt=[]
for fn in ('Main.pdf','Supplement.pdf'):
    with fitz.open(root/fn) as p: cnt.append(len(p));d.insert_pdf(p)
if out.exists():out.unlink()
d.save(out,garbage=4,deflate=True);d.close()
checks=[]
with fitz.open(out) as doc:
    for i,p in enumerate(doc):
        assert abs(p.rect.width-595.276)<1 and abs(p.rect.height-841.89)<1
        ws=p.get_text('words');lines=[s.strip() for s in p.get_text().splitlines() if s.strip()]
        assert ws and lines[-1]==str(i+1),(i+1,lines[-3:])
        assert not [w for w in ws if w[0]<24 or w[2]>571 or w[1]<18 or w[3]>824],i+1
        checks.append({'page':i+1,'A4_portrait':True,'continuous_number':True,'text_within_safe_bounds':True})
(root/'results/R23_pdf_preflight.json').write_text(json.dumps({'status':'PASS','main_pages':cnt[0],'supplement_pages':cnt[1],'authority_pages':sum(cnt),'pages':checks},indent=2)+'\n')
print(f'PASS: A4 {cnt[0]}+{cnt[1]}={sum(cnt)} pages')
