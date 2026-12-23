#!/usr/bin/env python3
"""Assemble 19 real A4 portrait pages, checking independent PDF page tree.
Each source page is placed on a new blank page to prevent inherited page-tree
counts and different MediaBox sizes from making a broken merged PDF.
"""
from pathlib import Path
import os
import fitz
BASE=Path(__file__).resolve().parent
parts=[
 ('device_josephson_seam.pdf',2),('device_spinful_nanowire.pdf',1),
 ('device_readout_connectivity.pdf',1),('device_parity_ring_R05.pdf',1),
 ('device_readout_R06.pdf',1),('device_thermal_parity_R07.pdf',1),
 ('device_parent_embedding_R08.pdf',1),('device_r09_bdg_poisson.pdf',1),
 ('device_r10_3d_poisson.pdf',2),('device_r11_em_london.pdf',2),
 ('device_r12_joint_fields.pdf',2),('device_r17_integrated.pdf',2),('device_r18_reference.pdf',1),('device_r19_handoff.pdf',1)]
merged=fitz.open()
for fname,npages in parts:
    src=fitz.open(BASE/fname)
    assert len(src)==npages,(fname,len(src),npages)
    for i,pg in enumerate(src):
        assert abs(pg.rect.width-595.27559)<.35,(fname,i)
        assert abs(pg.rect.height-841.88976)<.35,(fname,i)
        new=merged.new_page(width=595.27559,height=841.88976)
        new.show_pdf_page(new.rect,src,i)
    src.close()
assert len(merged)==19
outfile=BASE/'device_blueprint_A4.tmp.pdf'
merged.save(outfile,garbage=4,deflate=True)
merged.close()
# Independent re-open before any replacement.
chk=fitz.open(outfile)
assert len(chk)==19,len(chk)
for page in chk:
    assert abs(page.rect.width-595.27559)<.04
    assert abs(page.rect.height-841.88976)<.04
chk.close()
os.replace(outfile,BASE/'device_blueprint_A4.pdf')
print('PASS: 19 actual A4 pages (PyMuPDF page tree verified)')
