"""Recompile ONLY V30 and replace the V30 appendix in the latest cumulative PDF.
Use --initial-v29-zip PATH only for the original release construction.
"""
from pathlib import Path
import sys,zipfile,hashlib,fitz,subprocess,json
root=Path(__file__).resolve().parent
import os;os.chdir(root)
base_pages=192
out=Path('V30_AUTHORITY.pdf')
for _ in range(2):subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','V30.tex'],check=True,stdout=subprocess.DEVNULL)
if len(sys.argv)>1:
 assert sys.argv[1]=='--initial-v29-zip';z=zipfile.ZipFile(sys.argv[2]);assert z.testzip() is None
 for line in z.read('SHA256SUMS.txt').decode().splitlines():
  h,n=line.split(maxsplit=1);assert hashlib.sha256(z.read(n)).hexdigest()==h
 b=z.read('V29_AUTHORITY.pdf');base=fitz.open(stream=b,filetype='pdf');assert len(base)==base_pages
else:base=fitz.open(out)
new=fitz.open('V30.pdf');doc=fitz.open();doc.insert_pdf(base,from_page=0,to_page=base_pages-1);doc.insert_pdf(new);doc.set_metadata({'title':'Silicon Quantum-Dot GTSM V30 Cumulative Authority','author':'Han Jae Jun','subject':'V1–V30 research and benchmark design'});tmp=Path('V30_AUTHORITY.tmp.pdf');doc.save(tmp,garbage=4,deflate=True);doc.close();check=fitz.open(tmp)
# Page text and low-resolution raster comparison, no claim of same PDF bytes.
for i in range(base_pages):
 assert base[i].get_text()==check[i].get_text(),i
 assert base[i].get_pixmap(matrix=fitz.Matrix(.35,.35),alpha=False).samples==check[i].get_pixmap(matrix=fitz.Matrix(.35,.35),alpha=False).samples,i
for i in range(len(new)):
 assert new[i].get_text()==check[base_pages+i].get_text(),i
 assert new[i].get_pixmap(matrix=fitz.Matrix(.35,.35),alpha=False).samples==check[base_pages+i].get_pixmap(matrix=fitz.Matrix(.35,.35),alpha=False).samples,i
n=len(check);check.close();base.close();new.close();tmp.replace(out);print('PASS: original pages preserved by text and 0.35x raster, total',n)
