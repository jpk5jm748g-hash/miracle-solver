#!/usr/bin/env python3
"""Build the joint cumulative PDF while preserving the frozen R62 pages."""
from pathlib import Path
import subprocess, sys, hashlib, json, fitz
p=Path(__file__).resolve().parent
base=p/'QPCP_GTSM_R62_CUMULATIVE_20261124.pdf'
name='QPCP_JOINT_CLOSURE_20261125'
report=p/(name+'.pdf')
if '--compile' in sys.argv:
    subprocess.run(['latexmk','-pdf','-interaction=nonstopmode','-halt-on-error','-quiet',name+'.tex'],cwd=p,check=True)
if '--checks' in sys.argv:
    subprocess.run([sys.executable,'verify_joint_closure.py'],cwd=p,check=True)
out=p/'QPCP_R62_PLUS_JOINT_CUMULATIVE_20261125.pdf'
a=fitz.open(base); b=fitz.open(report); c=fitz.open()
c.insert_pdf(a); c.insert_pdf(b)
c.set_metadata({'title':'Quantum PCP — R62 authority and joint closure study','author':'Han Jae Jun','subject':'Frozen R62 plus restricted-input joint certificate'})
c.set_toc([[1,'Frozen R62 cumulative authority',1],[1,'Joint closure study, 25 November 2026',len(a)+1]])
c.save(out,garbage=3,deflate=True); c.close(); c=fitz.open(out)
assert len(a)==281 and len(c)==len(a)+len(b)
for j,doc in enumerate((a,b)):
    offset=0 if j==0 else len(a)
    for i,page in enumerate(doc):
        new=c[offset+i]; assert new.get_text()==page.get_text(); assert new.rect==page.rect
        m=fitz.Matrix(.65,.65)
        assert new.get_pixmap(matrix=m,alpha=False).samples==page.get_pixmap(matrix=m,alpha=False).samples
print(json.dumps({'baseline_pages':len(a),'new_pages':len(b),'combined_pages':len(c),'all_page_text_equal':True,'all_page_raster_equal_at_scale_0_65':True,'baseline_sha256':hashlib.sha256(base.read_bytes()).hexdigest()},indent=2))
