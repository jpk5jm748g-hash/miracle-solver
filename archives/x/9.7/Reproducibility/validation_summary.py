#!/usr/bin/env python3
"""R52 reproducible manuscript/source/PDF and numerical-evidence audit.
Does NOT certify physical fidelity, external reference metadata or all mathematics.
"""
from pathlib import Path
import re,json,collections,hashlib,math
import fitz
from decimal import Decimal
ROOT=Path(__file__).resolve().parent
MASTER=ROOT/'UNCERTAINTY_R52_CUMULATIVE.tex'
if not MASTER.exists(): MASTER=ROOT/'UNCERTAINTY_R51_CUMULATIVE.tex'
s=MASTER.read_text(encoding='utf-8')
parts={p.name:p.read_text(encoding='utf-8') for p in sorted(ROOT.glob('R*_section.tex'))}
active=s+'\n'+'\n'.join(parts.values())

def stripped(tex):
    return '\n'.join(re.split(r'(?<!\\)%',line,maxsplit=1)[0] for line in tex.split('\n'))
ss=stripped(s)
raw_s=stripped(active)
bib=re.findall(r'\\bibitem\s*\{([^}]+)\}',ss)
cites=[]
for m in re.finditer(r'\\cite(?:\[[^\]]*\])*\s*\{([^}]+)\}',raw_s):
    cites.extend([x.strip() for x in m.group(1).split(',')])
refs=re.findall(r'\\(?:eqref|ref|pageref|autoref)\s*\{([^}]+)\}',raw_s)
labels=re.findall(r'\\label\s*\{([^}]+)\}',raw_s)
figs=re.findall(r'\\includegraphics(?:\[[^\]]*\])?\s*\{([^}]+)\}',raw_s)
inputs=re.findall(r'\\input\s*\{([^}]+)\}',ss)
envs={}
for env in ('theorem','lemma','proposition','corollary','proof','align','equation','table','figure','abstract','thebibliography'):
    envs[env]={'start':len(re.findall(r'\\begin\{'+env+r'\}',raw_s)),'end':len(re.findall(r'\\end\{'+env+r'\}',raw_s))}
keys=collections.Counter(bib);labels_counts=collections.Counter(labels)
refs_c=collections.Counter(cites)
missing_graph=[]
for f in figs:
    p=ROOT/f
    if not p.exists() and not any(ROOT/(f+ext) for ext in ('.pdf','.png','.jpg','.jpeg') if (ROOT/(f+ext)).exists()):
        missing_graph.append(f)
missing_input=[p for p in inputs if not (ROOT/p).exists()]
tex_bad=[name for name,v in envs.items() if v['start']!=v['end']]

def get_num(key):
    pass
R50=json.loads((ROOT/'final_verification.json').read_text())
R51=json.loads((ROOT/'verification_10.json').read_text())
opt=json.loads((ROOT/'ac_control_optimized.json').read_text(),parse_float=Decimal)
vals=opt['control_nu_fraction']
exact_last=-sum(vals[:-1],Decimal(0)); exact_sum=sum(vals[:-1],Decimal(0))+exact_last
correction=exact_last-vals[-1]
baseline=float(R50['numerical_ideal_64syndrome_diamond_bound_12gates'])
slope=float(R51['smoothing_unitary_error_slope_per_second'])
T=float(R51['R50_T_seconds'])
noisesum=0.01-baseline-24*slope*5e-12
tex_references=ss.count('\\bibliography')
dois=re.findall(r'doi\.org/([^}\s]+)',ss)
# DOI collection from link target, duplicates
pdf=ROOT/'UNCERTAINTY_R52_CUMULATIVE.pdf'
if not pdf.exists(): pdf=ROOT/'UNCERTAINTY_R51_CUMULATIVE.pdf'
doc=fitz.open(pdf)
page_texts=[p.get_text(sort=True) for p in doc]
page_chars=[len(x.strip()) for x in page_texts]
page_dims=collections.Counter((round(p.rect.width),round(p.rect.height)) for p in doc)
# Extract visible bbox concerns: any glyph incl headers outside page
page_rects=[]
for i,p in enumerate(doc):
    out=0; clips=0
    for b in p.get_text('dict')['blocks']:
        if b.get('type')!=0: continue
        bb=fitz.Rect(b['bbox']);
        if bb.x0 < -0.5 or bb.y0 < -0.5 or bb.x1 > p.rect.width+0.5 or bb.y1 > p.rect.height+0.5:
            out+=1
        if bb.x1>p.rect.width-10 or bb.x0<10 or bb.y1>p.rect.height-10: clips+=1
    if out or clips: page_rects.append({'page':i+1,'out_blocks':out,'near_page_edge':clips})
# Every page has its text, but figure-heavy pages can be sparse
referpage=next((i+1 for i,t in enumerate(page_texts) if 'References' in t[:250]),None)
result={
    'original_source': 'R51 archive',
    'master_sha256': hashlib.sha256((ROOT/'UNCERTAINTY_R51_CUMULATIVE.tex').read_bytes()).hexdigest() if (ROOT/'UNCERTAINTY_R51_CUMULATIVE.tex').exists() else None,
    'latex_lines_master':len(s.splitlines()),
    'bib_total':len(bib),'unique_bib_total':len(keys),
    'bib_keys_duplicated':{k:v for k,v in keys.items() if v>1},
    'unique_cited_keys':len(refs_c),'number_of_citation_commands':len(re.findall(r'\\cite(?:\[[^\]]*\])*\s*\{([^}]+)\}',raw_s)),
    'missing_citations':sorted(set(cites)-set(bib)),
    'uncited_bibliography':sorted(set(bib)-set(cites)),
    'doi_url_count':len(dois),'duplicate_doi':{x:n for x,n in collections.Counter(dois).items() if n>1},
    'label_total':len(labels),'label_duplicates':{k:v for k,v in labels_counts.items() if v>1},
    'undefined_label_references':sorted(set(refs)-set(labels)),
    'env_counts':envs,'unbalanced_env':tex_bad,
    'section_inputs':inputs,'missing_section_inputs':missing_input,
    'includegraphics_count':len(figs),'missing_includegraphics':missing_graph,
    'pdf_pages':len(doc),'pdf_page_dims':str(dict(page_dims)),'pdf_zero_text_pages':[i+1 for i,k in enumerate(page_chars) if k==0],
    'pdf_sparse_text_pages':[i+1 for i,k in enumerate(page_chars) if k<55],
    'pdf_out_of_page_or_near_edge_text_blocks':page_rects,
    'bibliography_start_page':referpage,
    'R50_numerical_instrument_bound':baseline,
    'R51_smoothing_slope_s_inv':slope,
    'R51_sigma_s':5e-12,
    'R51_smoothing_12gates':24*slope*5e-12,
    'R51_model_sum':baseline+24*slope*5e-12,
    'R51_nominal_unallocated_budget':noisesum,
    'R50_twelve_gate_seconds':12*T,
    'exact_decimal_pulse_area':str(exact_sum),
    'last_amplitude_correction':str(correction),
    'R50_outward_rounded_interval_certificate':R50.get('outward_rounded_interval_certificate_for_entire_floating_point_optimization',None),
    'R50_full_3d_Maxwell_convergence':R50.get('actual_full_wave_3D_Maxwell_convergence',None),
    'R50_full_PF':R50.get('Pauli_Fierz_photon_ion_radial_motional_dynamics_complete',None),
    'R50_hardware_99percent':R50.get('materials_and_ancilla_reset_readout_99percent_hardware_certification',None),
    'R51_not_certified':R51.get('not_certified',[])
}
(ROOT/'validation_summary_05.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
print(json.dumps({k:result[k] for k in ['bib_total','unique_cited_keys','missing_citations','uncited_bibliography','label_total','label_duplicates','undefined_label_references','env_counts','unbalanced_env','section_inputs','missing_section_inputs','includegraphics_count','missing_includegraphics','pdf_pages','pdf_zero_text_pages','pdf_out_of_page_or_near_edge_text_blocks','R51_model_sum','R51_nominal_unallocated_budget','exact_decimal_pulse_area']},ensure_ascii=False,indent=2))
