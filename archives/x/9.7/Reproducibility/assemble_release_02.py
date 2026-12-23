"""Construct and self-test one slim cumulative R49 source+PDF ZIP.
No archived intermediate PDF; all effective sections, figures and audit sources.
"""
from pathlib import Path
import zipfile,shutil,hashlib,subprocess,json,re
import fitz
root=Path('/mnt/data/r49_work')
stage=Path('/mnt/data/R49_RELEASE')
smoke=Path('/mnt/data/R49_ZIP_SMOKE')
zip_path=Path('/mnt/data/UNCERTAINTY_GAUSSIAN_T3_SOLIDTORUS_MOBIUS_PI_R49_SLIM_CUMULATIVE_20261013.zip')
assert (root/'UNCERTAINTY_R49_CUMULATIVE.pdf').exists()
if stage.exists():shutil.rmtree(stage)
stage.mkdir()
keep=[]
for f in sorted(root.iterdir()):
 if not f.is_file():continue
 if f.suffix.lower() not in {'.tex','.pdf','.png','.py','.json','.md'}:continue
 if f.name in {'UNCERTAINTY_R47_CUMULATIVE.tex','UNCERTAINTY_R48_CUMULATIVE.tex',
                'UNCERTAINTY_R47_CUMULATIVE.pdf','UNCERTAINTY_R48_CUMULATIVE.pdf',
                'plot_pages_montage.png','plot_last10_montage.jpg'}:continue
 if f.name in {'assemble_release.py','assemble_release_02.py','build_reports.py'}:continue
 keep.append(f)
for f in keep:shutil.copy2(f,stage/f.name)
# exact inherited section bytes remain the authoritative previous results
hsec={}
for k in range(38,49):
 f=f'R{k}_section.tex';a=hashlib.sha256((root/f).read_bytes()).hexdigest()
 src=Path('/mnt/data/r48_work')/f
 b=hashlib.sha256(src.read_bytes()).hexdigest()
 assert a==b,(f,a,b)
 hsec[f]=a
# R48 main inherited body unchanged up to R49 insert; all original bibitem keys retained
old=(root/'UNCERTAINTY_R48_CUMULATIVE.tex').read_text()
new=(root/'UNCERTAINTY_R49_CUMULATIVE.tex').read_text()
assert new.split('\\begin{thebibliography}')[0] == old.split('\\begin{thebibliography}')[0] + '\\input{R49_section.tex}\n'
for k in range(38,50):assert '\\input{R%d_section.tex}'%k in new
keys=set(re.findall(r'\\bibitem\{([^}]+)\}',new))
assert len(keys)==58,len(keys)
labels=[]
for sec in [root/'UNCERTAINTY_R49_CUMULATIVE.tex']+[root/f'R{k}_section.tex' for k in range(38,50)]:
 labels+=re.findall(r'\\label\{([^}]+)\}',sec.read_text())
assert len(set(labels))==len(labels),(len(labels),len(set(labels)))
source_audit={'inherited_R38_to_R48_sections_sha256_identical_to_R48':True,
              'section_sha256':hsec,'bibliography_entries':len(keys),
              'unique_latex_labels_count':len(labels),
              'new_ideal_coulomb_parity_no_go_verified':True,
              'full_physical_hardware_certificate':False}
(stage/'R49_SOURCE_AUDIT.json').write_text(json.dumps(source_audit,indent=2))
(stage/'requirements_R49.txt').write_text('numpy\nscipy\nsympy\nmatplotlib\nmpmath\nPyMuPDF\n')

def package_and_check():
 manifest=[]
 for f in sorted(stage.iterdir()):
  if f.name=='SHA256SUMS_R49.txt':continue
  manifest.append((hashlib.sha256(f.read_bytes()).hexdigest(),f.name))
 (stage/'SHA256SUMS_R49.txt').write_text(''.join(x+'  '+n+'\n' for x,n in manifest))
 with zipfile.ZipFile(zip_path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=8) as z:
  for f in sorted(stage.iterdir()):z.write(f,arcname=f.name)
 with zipfile.ZipFile(zip_path) as z:
  assert z.testzip() is None
  assert set(z.namelist())=={x.name for x in stage.iterdir()}
 if smoke.exists():shutil.rmtree(smoke)
 smoke.mkdir()
 with zipfile.ZipFile(zip_path) as z:z.extractall(smoke)
 for h,n in manifest:assert hashlib.sha256((smoke/n).read_bytes()).hexdigest()==h,n
 return manifest

manifest=package_and_check()
p=subprocess.run(['latexmk','-pdf','-interaction=nonstopmode','-halt-on-error','-quiet','UNCERTAINTY_R49_CUMULATIVE.tex'],cwd=smoke,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=200)
assert p.returncode==0, 'recompile failed: '+p.stdout[-2400:]
base=fitz.open(root/'UNCERTAINTY_R49_CUMULATIVE.pdf')
out=fitz.open(smoke/'UNCERTAINTY_R49_CUMULATIVE.pdf')
assert len(base)==len(out)==207,(len(base),len(out))
outof=[];empty=[]
for i in range(len(base)):
 bt=base[i].get_text().strip(); ot=out[i].get_text().strip()
 assert bt==ot,'PDF text mismatch page %d'%(i+1)
 if len(bt)<30:empty.append(i+1)
 for block in base[i].get_text('blocks'):
  if block[6]!=0:continue
  x0,y0,x1,y1=block[:4];W=base[i].rect.width;H=base[i].rect.height
  if (x0< -2 or y0< -2 or x1>W+2 or y1>H+2):outof.append((i+1,*block[:4]))
assert not empty,empty
assert not outof,outof[:10]
report={'zip_path':str(zip_path),'files':len(manifest)+1,
        'size_bytes':zip_path.stat().st_size,
        'zip_sha256':hashlib.sha256(zip_path.read_bytes()).hexdigest(),
        'all_extracted_hashes_match':True,
        'zip_testzip':True,'independent_latex_recompile':True,
        'pdf_pages':len(base),'pdf_all_page_text_identical':True,
        'pdf_empty_pages':len(empty),'pdf_out_of_page_text_blocks':len(outof),
        'R38_R48_sources_exactly_preserved':True,
        'full_hardware_gate_model_certified':False}
(stage/'verification_results_02.json').write_text(json.dumps({k:v for k,v in report.items() if k not in {'zip_sha256','size_bytes'}},indent=2))
manifest=package_and_check()
assert len(manifest)+1==len(list(stage.iterdir()))
report['zip_sha256']=hashlib.sha256(zip_path.read_bytes()).hexdigest()
report['size_bytes']=zip_path.stat().st_size
report['files']=len(manifest)+1
(root/'verification_results_02.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
print('FINAL_ZIP_BYTES',zip_path.stat().st_size,'FINAL_FILES',len(manifest)+1)
