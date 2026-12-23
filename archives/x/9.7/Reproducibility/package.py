#!/usr/bin/env python3
"""Final cumulative article ZIP; source, all figures and executable checks, no duplicate historical PDFs."""
from pathlib import Path
import hashlib, json, os, shutil, zipfile
root=Path(__file__).resolve().parent
out=Path('/mnt/data')
archive=out/'UNCERTAINTY_GAUSSIAN_T3_SOLIDTORUS_MOBIUS_PI_R54_FINAL_CUMULATIVE_20261014.zip'
pdfout=out/'UNCERTAINTY_R54_CUMULATIVE_20261014.pdf'
sourcepdf=root/'UNCERTAINTY_R54_CUMULATIVE.pdf'
assert sourcepdf.exists() and (root/'structure_validation_summary.json').exists()
checks=json.loads((root/'structure_validation_summary.json').read_text())
runs=json.loads((root/'regression_02.json').read_text())
assert checks['audit_pass'] and len(runs)==27 and all(x['status']=='PASS' for x in runs)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
files=[]
for p in sorted(root.iterdir()):
 if not p.is_file():continue
 if p.name in {'UNCERTAINTY_R53_CUMULATIVE.pdf', 'UNCERTAINTY_R53_CUMULATIVE.tex', 'plot_FIGURE_PAGE_PREVIEW.png',
                'UNCERTAINTY_R54_CUMULATIVE.aux','UNCERTAINTY_R54_CUMULATIVE.out','UNCERTAINTY_R54_CUMULATIVE.fls','UNCERTAINTY_R54_CUMULATIVE.fdb_latexmk','R54_REGRESSION_PID.txt',
                'R54_REGRESSION_RUNNING.log','AUDIT_MASTER_KO_R53.md','README_KO_R53.md','SHA256SUMS_R53.txt','zip_manifest.json','SHA256SUMS_R54.txt'}:continue
 if p.suffix.lower() in {'.tex','.py','.png','.jpeg','.pdf','.json','.md'} or p.name=='latex_build.log':
   files.append((p,p.name))
for d in ['R52_LOGS','R53_LOGS','R54_LOGS']:
 if (root/d).is_dir():
   for p in sorted((root/d).rglob('*')):
     if p.is_file():files.append((p,p.relative_to(root).as_posix()))
assert all((root/f'R{i}_section.tex') in [p for p,_ in files] for i in range(38,54))
assert sourcepdf in [p for p,_ in files]
assert (root/'R54_DEVICE_CONCEPT.jpeg') in [p for p,_ in files]
assert len(set(a for _,a in files))==len(files)
manifest={'master_pdf':'UNCERTAINTY_R54_CUMULATIVE.pdf',
 'master_latex':'UNCERTAINTY_R54_CUMULATIVE.tex',
 'source_image':'R54_DEVICE_CONCEPT.jpeg',
 'master_pdf_sha256':sha(sourcepdf),
 'structure_audit_pass':True,'regression_cases':27,'regression_pass':27,
 'original_ref_count':58,'added_ref_count':150,'combined_ref_count':208,
 'file_count_without_manifest_files':len(files),
 'files':{path:{'sha256':sha(p),'bytes':p.stat().st_size} for p,path in files}}
(root/'zip_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
sha_text=''.join(f'{manifest["files"][name]["sha256"]}  {name}\n' for _,name in files)
(root/'SHA256SUMS_R54.txt').write_text(sha_text)
files.extend([(root/'SHA256SUMS_R54.txt','SHA256SUMS_R54.txt'),(root/'zip_manifest.json','zip_manifest.json')])
# Deterministic ordering, fixed zip timestamps and precomputed hashes.
with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=8,allowZip64=True) as z:
 for p,name in sorted(files,key=lambda q:q[1]):
    i=zipfile.ZipInfo(filename=name,date_time=(2026,10,14,7,30,0))
    i.compress_type=zipfile.ZIP_DEFLATED
    i.external_attr=0o644<<16
    z.writestr(i,p.read_bytes(),compress_type=zipfile.ZIP_DEFLATED,compresslevel=8)
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    names=set(z.namelist());assert len(names)==len(files)
    for key in ['UNCERTAINTY_R54_CUMULATIVE.pdf','UNCERTAINTY_R54_CUMULATIVE.tex','R54_DEVICE_CONCEPT.jpeg',
                'added_reference_catalog.json','structure_validation_summary.json','AUDIT_MASTER_KO_R54.md',
                'regression_02.json','R54_REFERENCE_PROVENANCE.md','zip_manifest.json','SHA256SUMS_R54.txt']:
        assert key in names,key
    for name,metadata in manifest['files'].items():
        assert hashlib.sha256(z.read(name)).hexdigest()==metadata['sha256'],name
shutil.copyfile(sourcepdf,pdfout)
assert sha(sourcepdf)==sha(pdfout)
print(json.dumps({'archive':str(archive),'archive_bytes':archive.stat().st_size,'archive_sha256':sha(archive),
'zip_members':len(files),'pdf':str(pdfout),'pdf_bytes':pdfout.stat().st_size,'pdf_sha256':sha(pdfout),
'original_figure_sha256':sha(root/'R54_DEVICE_CONCEPT.jpeg'),
'internal_pdf_hash_pass':True,'integrity_pass':True},ensure_ascii=False,indent=2))
