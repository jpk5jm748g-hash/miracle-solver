#!/usr/bin/env python3
"""Exhaustive machine-checkable R34 integrity coverage, NOT a full proof checker.

Scope: all source files, bibliography/cites, mathematical cross-references,
figure assets, PDF pages, hyperlink presence, archive exclusion, code syntax.
"""
from pathlib import Path
import re, json, hashlib, collections, ast, math, subprocess
import fitz
ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'src'; TEX=sorted(SRC.glob('*.tex'))
TEXT='\n'.join(p.read_text(encoding='utf-8',errors='replace') for p in TEX)
PAPER=(SRC/'paper.tex').read_text(encoding='utf-8')
BIB=PAPER.split('\\begin{thebibliography}',1)[0]
keys=re.findall(r'\\bibitem(?:\[[^]]*\])?\{([^}]+)\}',PAPER)
cites=[]
for block in re.findall(r'\\cite(?:\[[^]]*\])?\{([^}]+)\}',TEXT):
    cites.extend(s.strip() for s in block.split(','))
refs=[]
for cmd in ('ref','eqref','autoref','pageref','cref','Cref'):
    refs += re.findall(r'\\'+cmd+r'\{([^}]+)\}',TEXT)
labels=re.findall(r'\\label\{([^}]+)\}',TEXT)
inputs=re.findall(r'\\input\{([^}]+)\}',PAPER)
missing_inputs=[n for n in inputs if not (SRC/(n if n.endswith('.tex') else n+'.tex')).is_file()]
arts=re.findall(r'\\includegraphics(?:\[[^\]]*\])?\s*\{([^}]+)\}',TEXT)
arts+=['../figures/'+g for g in re.findall(r'\\fullfig\{[^}]+\}\{([^}]+)\}',TEXT) if not '#' in g]
missing_art=[x for x in arts if '#' not in x and not (SRC/x).is_file()]
dois=re.findall(r'\\href\{https?://doi.org/([^}]+)\}',PAPER)
source_scripts=sorted(SRC.glob('*.py'))
syntax_errors=[]
for s in source_scripts:
    try:ast.parse(s.read_text(encoding='utf-8'))
    except SyntaxError as e:syntax_errors.append((s.name,str(e)))
py_report_scripts=sorted((ROOT/'audit').glob('*.py'))
for s in py_report_scripts:
    try:ast.parse(s.read_text(encoding='utf-8'))
    except SyntaxError as e:syntax_errors.append((s.name,str(e)))
archives=[str(p.relative_to(ROOT)) for p in ROOT.rglob('*') if p.is_file() and (p.suffix.lower() in ('.zip','.tar','.gz','.7z') or p.name.endswith(('.bak','.old')))]
formal=collections.Counter(); per_module=[]
for t in TEX:
    src=t.read_text(errors='replace')
    n={env:len(re.findall(r'\\begin\{'+env+r'\}',src)) for env in ('theorem','corollary','proposition','lemma','proof')}
    for k,v in n.items():formal[k]+=v
    section=re.findall(r'\\section(?:\[[^\]]*\])?\{([^\n]+)',src)
    per_module.append({'source':t.name,'lines':len(src.splitlines()),'formal_statements':sum(n[z] for z in ('theorem','corollary','proposition','lemma')),'proof_environments':n['proof'],'main_sections':len(section),'cite_mentions':sum(len(x.split(',')) for x in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}',src))})

pdf=fitz.open(ROOT/'paper.pdf')
# The historical atlas builder PDF is NOT shipped as a separate publication;
# use the ten landscape pages already integrated into the one article.
atlas=[page for page in pdf if page.rect.width>page.rect.height]
counts=collections.Counter((round(p.rect.width),round(p.rect.height)) for p in pdf)
invalid_bbox=[]; empty_pages=[]; bad_glyph_pages=[]
for i,page in enumerate(pdf):
    txt=page.get_text()
    if len(txt.strip())<55:empty_pages.append(i+1)
    if '\ufffd' in txt or '\u25a0' in txt:bad_glyph_pages.append(i+1)
    for b in page.get_text('dict')['blocks']:
        if b['type']!=0:continue
        for line in b.get('lines',[]):
            for span in line.get('spans',[]):
                if not span.get('text','').strip():continue
                x0,y0,x1,y1=span['bbox'];width=page.rect.width;height=page.rect.height
                if x0<-.75 or y0<-.75 or x1>width+.75 or y1>height+.75:
                    invalid_bbox.append({'page':i+1,'text':span['text'][:60],'box':[round(v,2) for v in span['bbox']]})

header_markup=pdf[165].get_text() # page 166 in current layout
figcaption=pdf[164].get_text() # last portrait apparatus intro
reference_pages=[i+1 for i,p in enumerate(pdf) if p.get_text().lstrip().startswith('References')]
# The references start page should come after atlas; alternatively scan bibliography marker.
reference_pages=[i+1 for i,p in enumerate(pdf) if '\nReferences\n' in '\n'+p.get_text()]
sections=pdf.get_toc()
user_img=ROOT/'figures/user_helmholtz_concept.jpeg'
log=(ROOT/'paper.log').read_text(errors='replace')

out={
  'audit_version':'R34',
  'scope':'Exhaustive static/format/source inventory; selected independent mathematics. This is NOT an automated theorem proof.',
  'single_article_pdf':'paper.pdf',
  'pdf_pages':len(pdf),'atlas_pages':len(atlas),
  'page_dimensions':{str(k):v for k,v in counts.items()},
  'toc_bookmarks':len(sections),'main_section_count':len(re.findall(r'\\section(?:\[[^\]]*\])?\{',TEXT)),
  'bibliography_entries':len(keys),'bibliography_unique_keys':len(set(keys)),
  'distinct_cited_keys':len(set(cites)),'cite_occurrences':len(cites),
  'missing_citation_keys':sorted(set(cites)-set(keys)),
  'unused_bibliography_keys':sorted(set(keys)-set(cites)),
  'duplicate_bibliography_keys':[x for x,n in collections.Counter(keys).items() if n>1],
  'doi_links':len(dois),'distinct_DOIs':len(set(dois)),'duplicate_DOIs':[x for x,n in collections.Counter(d.lower() for d in dois).items() if n>1],
  'latex_modules':len(TEX),'article_source_inputs':len(inputs),'missing_source_inputs':missing_inputs,
  'labels':len(labels),'duplicate_labels':[x for x,n in collections.Counter(labels).items() if n>1],
  'missing_latex_refs':sorted(set(refs)-set(labels)),
  'graphic_references':len(arts),'missing_graphic_assets':missing_art,
  'source_py_files':len(source_scripts),'audit_py_files':len(py_report_scripts),'py_syntax_failures':syntax_errors,
  'formal_environment_counts':dict(formal),'source_module_inventory':per_module,
  'pdf_dead_or_empty_pages':empty_pages,'pdf_replacement_glyph_pages':bad_glyph_pages,
  'pdf_outside_page_text_boxes':invalid_bbox,
  'pdf_hyperlinks':sum(len(page.get_links()) for page in pdf),
  'overfull_hboxes':len(re.findall(r'Overfull \\hbox',log)),
  'math_bookmark_pdfstring_warnings':len(re.findall(r'Token not allowed in a PDF string',log)),
  'undefined_citations_in_final_log':len(re.findall(r"Citation `[^']+' on page .*undefined",log)),
  'undefined_references_in_final_log':len(re.findall(r"Reference `[^']+' on page .*undefined",log)),
  'user_image_sha256':hashlib.sha256(user_img.read_bytes()).hexdigest(),
  'archive_artifacts':archives,
  'nonfabrication_visual':('concept render, not a fabricated' in figcaption) and ('no such compound' in atlas[0].get_text().lower()),
  'material_gate_r29':json.loads((ROOT/'results/R29_EVIDENCE_GATE.json').read_text()),
  'scientific_verdict':'The reduced-operator mathematical claims and checked local identities do NOT supply a material-specific unconditional ambient-pressure 300 K bulk superconductivity theorem.'
}
mandatory={
 'one_article':bool(len(pdf)>160 and len(sections)>=35),
 'ten_atlas_pages':len(atlas)==10,
 'all_citations_resolve':len(keys)==len(set(keys))==len(set(cites))==227 and set(keys)==set(cites),
 'all_refs_resolve':not(out['missing_latex_refs'] or out['duplicate_labels']),
 'all_graphics_resolve':not missing_art,
 'all_source_inputs_resolve':not missing_inputs,
 'all_py_parse':not syntax_errors,
 'no_historical_archives':not archives,
 'page_text_inside_boundaries':not invalid_bbox,
 'no_blank_pages':not empty_pages,
 'no_missing_glyph':not bad_glyph_pages,
 'no_overfull_boxes':out['overfull_hboxes']==0,
 'no_pdf_math_string_warnings':out['math_bookmark_pdfstring_warnings']==0,
 'no_undefined_cites_in_final_compilation':out['undefined_citations_in_final_log']==0,
 'no_undefined_refs_in_final_compilation':out['undefined_references_in_final_log']==0,
 'original_user_concept_image_unchanged':out['user_image_sha256']=='cc6b62d6a47d90bd327c79257d33253baf1ac405b842f7d8bce0da97a4a523ee',
}
out['formal_integrity_tests']=mandatory
out['FORMAL_INTEGRITY_PASS']=all(mandatory.values())
output=ROOT/'audit/R34_FULL_STATIC_AUDIT.json'
output.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ('source_module_inventory','material_gate_r29')},indent=2,ensure_ascii=False)[:12000])
raise SystemExit(0 if out['FORMAL_INTEGRITY_PASS'] else 1)
