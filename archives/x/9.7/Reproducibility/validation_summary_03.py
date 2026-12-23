#!/usr/bin/env python3
"""Reproducible structural and integrity audit of the complete R54 source and PDF.
This is not an independent semantic proof check of every mathematical theorem.
"""
import collections, hashlib, json, re, zipfile
from pathlib import Path
import fitz

root=Path(__file__).resolve().parent
archive=Path('/mnt/data/UNCERTAINTY_GAUSSIAN_T3_SOLIDTORUS_MOBIUS_PI_R53_SLIM_CUMULATIVE_20261014.zip')
image=Path('/mnt/data/E037E090-178A-4B12-BB45-C38221B5DF72.jpeg')
read=lambda p: p.read_text(encoding='utf8')
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
with zipfile.ZipFile(archive) as z:
    files={p.rsplit('/',1)[-1]:p for p in z.namelist() if not p.endswith('/')}
    frozen_main=z.read(files['UNCERTAINTY_R53_CUMULATIVE.tex']).decode('utf8')
    original_sections={f'R{i}_section.tex':z.read(files[f'R{i}_section.tex']).decode('utf8') for i in range(38,54)}
new_main=read(root/'UNCERTAINTY_R54_CUMULATIVE.tex')
new_sections={k:read(root/k) for k in original_sections}
all_new=new_main+'\n'+'\n'.join(new_sections.values())
all_old=frozen_main+'\n'+'\n'.join(original_sections.values())

# R54 additions are editorial notes, refs and the picture, not modifications of inherited proofs.
citation_note=re.compile(r'\n\\noindent [^\n]+\\cite\{R54New\d{3}(?:,R54New\d{3})*\}\.\\par\n')
stripnotes=lambda s:citation_note.sub('',s)
removed_notes={name:len(citation_note.findall(s)) for name,s in new_sections.items()}
preserved_sections={name:stripnotes(new_sections[name])==original_sections[name] for name in original_sections}

clean_main=stripnotes(new_main)
clean_main=clean_main.replace('Quantum Uncertainty, Maxwell-Matter Coupling and Complete Instrument Criteria R54','Quantum Uncertainty, Maxwell-Matter Coupling and Complete Instrument Criteria R53')
notice=(r'\noindent R54 integrates an author-supplied conceptual apparatus illustration and 150 additional scholarly references throughout the original mathematical sections. No new physical calibration is inferred from this image or from these citations.'+'\n')
clean_main=clean_main.replace(notice,'')
clean_main=clean_main.replace(r'\input{R54_device_figure.tex}'+'\n','')
clean_main=clean_main.replace(r'\begin{thebibliography}{208}',r'\begin{thebibliography}{58}')
clean_main=re.sub(r'\n% R54 addition: 150 identifiable, nonduplicate scholarly publications\.\n.*?(?=\\end\{thebibliography\})','',clean_main,flags=re.S)
main_preserved=(clean_main==frozen_main)
if not main_preserved:
    import difflib
    diff=list(difflib.unified_diff(frozen_main.splitlines(),clean_main.splitlines(),n=2))
    print('MAIN DIF (first 60 lines)\n'+'\n'.join(diff[:60]))

oldbibkeys=re.findall(r'\\bibitem(?:\[[^]]+\])?\{([^}]+)\}',frozen_main)
newbibkeys=re.findall(r'\\bibitem(?:\[[^]]+\])?\{([^}]+)\}',new_main)
citations=[k.strip() for a in re.findall(r'\\cite(?:\[[^]]+\])?\{([^}]+)\}',all_new) for k in a.split(',')]
catalog=json.loads(read(root/'added_reference_catalog.json'))
labels=re.findall(r'\\label\{([^}]+)\}',all_new)
oldlabels=re.findall(r'\\label\{([^}]+)\}',all_old)
refs=re.findall(r'\\(?:eqref|ref|autoref|pageref)\{([^}]+)\}',all_new)
duplabs=[k for k,n in collections.Counter(labels).items() if n>1]
proofs={n:len(re.findall(r'\\begin\{'+n+r'\}',all_new)) for n in ['theorem','lemma','proposition','corollary','proof']}
oldproofs={n:len(re.findall(r'\\begin\{'+n+r'\}',all_old)) for n in ['theorem','lemma','proposition','corollary','proof']}
missing_graphics=[]
for e in re.findall(r'\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}',all_new):
    if not any((root/(e+s)).exists() for s in ['', '.png','.pdf','.jpg','.jpeg']): missing_graphics.append(e)
missing_inputs=[]
for e in re.findall(r'\\input\{([^}]+)\}',all_new):
    if not any((root/(e+s)).exists() for s in ['', '.tex']): missing_inputs.append(e)

pdf=fitz.open(root/'UNCERTAINTY_R54_CUMULATIVE.pdf')
blank=[];cropped=[];last_chars=0;unique_images=set()
for ix,p in enumerate(pdf):
    txt=p.get_text()
    if len(txt.strip())<15:blank.append(ix+1)
    last_chars+=len(txt)
    for d in p.get_text('blocks'):
        x0,y0,x1,y1,*_=d
        if x0<-2 or y0<-2 or x1>p.rect.width+2 or y1>p.rect.height+2:
            cropped.append({'page':ix+1,'box':[round(q,1) for q in [x0,y0,x1,y1]],'page_size':[p.rect.width,p.rect.height]})
    for img in p.get_images(full=True):unique_images.add(img[0])
log=read(root/'UNCERTAINTY_R54_CUMULATIVE.log')

r={
 'R53_math_main_byte_exact_after_removing_editorial_additions':main_preserved,
 'R38_to_R53_math_sections_byte_exact_after_removing_editorial_additions':all(preserved_sections.values()),
 'section_original_text_preserved':preserved_sections,
 'citation_notes_16_included_sections':removed_notes,
 'R53_existing_bibliography_unchanged':newbibkeys[:len(oldbibkeys)]==oldbibkeys,
 'R53_old_reference_count':len(oldbibkeys),
 'R54_new_reference_count':len(catalog),
 'R54_total_reference_count':len(newbibkeys),
 'R54_reference_keys_unique':len(newbibkeys)==len(set(newbibkeys)),
 'R54_missing_citations':sorted(set(citations)-set(newbibkeys)),
 'R54_unreferenced_bibliography':sorted(set(newbibkeys)-set(citations)),
 'R54_150_all_cited':all(d['key'] in citations for d in catalog),
 'R54_references_spread_over_sections':55+len(removed_notes),
 'R54_title_normalization_duplicates':len(catalog)-len(set(re.sub('[^a-z0-9]','',d['title'].lower()) for d in catalog)),
 'R54_source_labels':len(labels),
 'R53_source_labels':len(oldlabels),
 'R54_duplicate_labels':duplabs,
 'R54_missing_ref_labels':sorted(set(refs)-set(labels)),
 'proof_environments_R53':oldproofs,
 'proof_environments_R54':proofs,
 'original_proof_environment_counts_preserved':proofs==oldproofs,
 'R54_missing_figures':missing_graphics,
 'R54_missing_tex_inputs':missing_inputs,
 'R54_rendered_pages':len(pdf),
 'R54_blank_pages':blank,
 'R54_text_overflow_pages':cropped[:25],
 'R54_unique_pdf_image_xrefs':len(unique_images),
 'R54_overfull_box_messages':len(re.findall(r'Overfull \\[hv]box',log)),
 'R54_underfull_box_messages':len(re.findall(r'Underfull \\[hv]box',log)),
 'R54_undefined_reference_warnings':bool(re.search(r'undefined references|Citation.*undefined',log,re.I)),
 'R54_latex_compile_fatal_errors':bool(re.search(r'^! (?:LaTeX|Emergency stop|Undefined control sequence)',log,re.M)),
 'figure_byte_identical_to_uploaded':sha(image)==sha(root/'R54_DEVICE_CONCEPT.jpeg'),
 'figure_sha256':sha(root/'R54_DEVICE_CONCEPT.jpeg'),
 'pdf_sha256':sha(root/'UNCERTAINTY_R54_CUMULATIVE.pdf'),
 'R54_text_extracted_characters':last_chars,
 'document_contains_figure_label':r'\label{fig:R54_device_concept}' in read(root/'R54_device_figure.tex'),
 'status_note':'Structural full-source audit + PDF geometry. NOT a complete independent proof of 284 theorem proofs, nor physical experiment.'
}
corechecks=['R53_math_main_byte_exact_after_removing_editorial_additions','R38_to_R53_math_sections_byte_exact_after_removing_editorial_additions','R53_existing_bibliography_unchanged','R54_reference_keys_unique','R54_150_all_cited','original_proof_environment_counts_preserved','figure_byte_identical_to_uploaded','document_contains_figure_label']
fail=[k for k in corechecks if not r[k]]
fail+=([f'{k} nonempty' for k in ['R54_missing_citations','R54_unreferenced_bibliography','R54_duplicate_labels','R54_missing_ref_labels','R54_missing_figures','R54_missing_tex_inputs','R54_blank_pages','R54_text_overflow_pages'] if r[k]])
if r['R54_total_reference_count']!=208 or r['R54_new_reference_count']!=150: fail+=['reference count mismatch']
if r['R54_latex_compile_fatal_errors'] or r['R54_undefined_reference_warnings']:fail+=['LaTeX warnings']
r['audit_pass']=(not fail)
r['audit_fail_reasons']=fail
(root/'structure_validation_summary.json').write_text(json.dumps(r,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({k:v for k,v in r.items() if k not in ('section_original_text_preserved','citation_notes_16_included_sections','figure_sha256','pdf_sha256')},indent=2,ensure_ascii=False))
if fail:exit(1)
