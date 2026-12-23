from pathlib import Path
import zipfile,shutil,hashlib,subprocess,json,os,re,time
import fitz
root=Path('/mnt/data/r48_work');stage=Path('/mnt/data/R48_RELEASE');zip_path=Path('/mnt/data/UNCERTAINTY_GAUSSIAN_T3_SOLIDTORUS_MOBIUS_PI_R48_SLIM_CUMULATIVE_20261013.zip');smoke=Path('/mnt/data/R48_ZIP_SMOKE')
if stage.exists():shutil.rmtree(stage)
stage.mkdir()
keep=[]
for f in sorted(root.iterdir()):
 if not f.is_file():continue
 if f.suffix.lower() not in {'.tex','.pdf','.png','.py','.json','.md'}: continue
 if f.name in {'UNCERTAINTY_R47_CUMULATIVE.pdf','UNCERTAINTY_R47_CUMULATIVE.tex'}:continue
 keep.append(f)
for f in keep:shutil.copy2(f,stage/f.name)
(stage/'requirements_R48.txt').write_text('numpy==2.3.5\nscipy==1.17.0\nmatplotlib==3.10.8\nmpmath==1.3.0\nPyMuPDF==1.26.7\n')
manifest=[]
for f in sorted(stage.iterdir()):
 if f.name=='SHA256SUMS_R48.txt':continue
 sha=hashlib.sha256(f.read_bytes()).hexdigest()
 manifest.append((sha,f.name))
(stage/'SHA256SUMS_R48.txt').write_text('\n'.join(x+'  '+y for x,y in manifest)+'\n')
with zipfile.ZipFile(zip_path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=8) as z:
 for f in sorted(stage.iterdir()):z.write(f,arcname=f.name)
with zipfile.ZipFile(zip_path) as z:
 bad=z.testzip();assert bad is None,bad
 assert set(z.namelist())=={x.name for x in stage.iterdir()}
if smoke.exists():shutil.rmtree(smoke)
smoke.mkdir()
with zipfile.ZipFile(zip_path) as z:z.extractall(smoke)
for sh,name in manifest:
 assert hashlib.sha256((smoke/name).read_bytes()).hexdigest()==sh,name
# Independent compilation without borrowing installed working-directory sources
p=subprocess.run(['latexmk','-pdf','-interaction=nonstopmode','-halt-on-error','-quiet','UNCERTAINTY_R48_CUMULATIVE.tex'],cwd=smoke,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=115)
assert p.returncode==0,'LaTeX compilation failure: '+p.stdout[-2000:]
base=fitz.open(root/'UNCERTAINTY_R48_CUMULATIVE.pdf');out=fitz.open(smoke/'UNCERTAINTY_R48_CUMULATIVE.pdf');assert len(base)==len(out)==200
for i in range(200):
 assert base[i].get_text().strip()==out[i].get_text().strip(),f'PDF text mismatch p{i+1}'
 assert len(base[i].get_text().strip())>30
 for b in base[i].get_text('blocks'):
  if b[6]!=0:continue
  x0,y0,x1,y1=b[:4];W=base[i].rect.width;H=base[i].rect.height
  assert -2<=x0 and -2<=y0 and x1<=W+2 and y1<=H+2,(i,b)
sha=hashlib.sha256(zip_path.read_bytes()).hexdigest()
print(json.dumps({'zip':str(zip_path),'size_bytes':zip_path.stat().st_size,'zip_sha256':sha,'files':len(keep)+2,'zip_testzip':True,'independent_recompile_pages':len(out),'all_pdf_pages_text_identical':True,'no_empty_or_out_of_page_text':True,'manifest_count':len(manifest)},indent=2))
(root/'verification_results.json').write_text(json.dumps({'zip':str(zip_path),'size_bytes':zip_path.stat().st_size,'zip_sha256':sha,'file_count':len(keep)+2,'source_files_sha256_all_match':True,'independent_recompile_pages':len(out),'all_pdf_pages_text_identical':True,'pdf_empty_and_out_of_page_text':0},indent=2))
