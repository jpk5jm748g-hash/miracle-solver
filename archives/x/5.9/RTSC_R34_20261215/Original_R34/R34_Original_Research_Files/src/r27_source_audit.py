#!/usr/bin/env python3
"""Source audit: structural integrity, math-claim scope flags, source-backed figures.
Structural checks do not establish physics truth of a graph or theorem.
"""
import os,re,json,subprocess,sys
from pathlib import Path
import fitz
ROOT=Path(__file__).resolve().parent.parent
SRC=ROOT/'src'
primary=SRC/'paper.tex'
tex_files=sorted(SRC.glob('*.tex'))
texts={x.name:x.read_text(encoding='utf-8') for x in tex_files}
all_text='\n'.join(texts.values())
file_graphics=[];missing=[];picture_integrity=[]
for fn,txt in texts.items():
    for name in re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}',txt):
        image=(SRC/name)
        file_graphics.append({'source':fn,'reference':name,'exists':image.exists()})
        if not image.exists():missing.append(str(image))
        elif image.suffix.lower()=='.pdf':
            try:
                doc=fitz.open(str(image)); valid=len(doc)>0
                # inspect one page text/media structurally; math content separate.
                totalimages=sum(len(p.get_images(full=True)) for p in doc)
                picture_integrity.append({'path':str(image.relative_to(ROOT)),'pages':len(doc),'embedded_raster_count':totalimages,'wellformed':valid})
            except Exception as e:missing.append(f'{image}: PDF error: {e}')
labels=[]
for x in tex_files: labels.extend(re.findall(r'\\label\{([^}]+)\}',texts[x.name]))
from collections import Counter
clabel=Counter(labels)
dup=[k for k,v in clabel.items() if v>1]
refs=re.findall(r'\\(?:eqref|ref|pageref|autoref)\{([^}]+)\}',all_text)
missingrefs=sorted(set(refs)-set(labels))
biblabels=set(re.findall(r'\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}',all_text))
cites=[]
for group in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}',all_text):
    cites.extend([x.strip() for x in group.split(',')])
missingcites=sorted(set(cites)-biblabels)
files=[p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*') if p.is_file()]
material=[x for x in files if x.lower().endswith(('.cif','.poscar','.vasp','.xyz','.upf','.h5','.hdf5','.gpw'))]
# Photos are NOT derived from any graph in this archive; no purported specimen photo created.
new_images=[x for x in file_graphics if 'r27_' in x['reference']]
audit={
 'audit_label':'R27 source structure and evidence scope (not a universal physical proof check)',
 'tex_source_count':len(tex_files),
 'source_referenced_figure_count':len(file_graphics),
 'unique_figure_pdf_count':len(set(x['path'] for x in picture_integrity)),
 'checked_PDF_figure_pages_total':sum(x['pages'] for x in picture_integrity),
 'unresolved_image_paths':missing,
 'defined_tex_labels':len(labels),
 'duplicate_tex_labels':dup,
 'crossrefs':len(refs),'unresolved_crossrefs':missingrefs,
 'defined_bibliography_keys':len(biblabels),
 'citations':len(cites),'unresolved_citations':missingcites,
 'validated_R27_plot_references':new_images,
 'candidate_crystal_or_ab_initio_structure_files':material,
 'exact_atomistic_0p1MPa_300K_superconductor_demonstrated':False,
 'manufacturing_ready':False,
 'no_specimen_photo_is_claimed':True,
 'status_ledger':{
 'R01_R08':'analytic toy spectral models, not material computations',
 'R09_R20':'partial screened-response identities and specific no-gap reduced-model results; no solved full conserving superconducting phase',
 'R21':'large projected BCS trial gap and positive approximate phase curvature; bare hopping externally increased, no atomistic parent identification',
 'R22_R26':'small-cluster unprojected and mathematically controlled phonon and current truncations, not positive bulk q-to-0 Meissner certificate',
 'R27':'exact parent thermal LF variational upper bound and fixed-charge ODLRO-trial dephasing penalty; physical equilibrium not settled'}
 }
(ROOT/'results/AUDIT_R27.json').write_text(json.dumps(audit,indent=2))
print('R27_AUDIT',json.dumps({k:audit[k] for k in ['tex_source_count','source_referenced_figure_count','unique_figure_pdf_count','unresolved_image_paths','duplicate_tex_labels','unresolved_crossrefs','unresolved_citations','candidate_crystal_or_ab_initio_structure_files']},indent=2))
if missing or dup or missingrefs or missingcites:sys.exit(2)
