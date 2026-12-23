#!/usr/bin/env python3
"""Source and quantitative engineering quality gate. Evidence audit, not material certification."""
from pathlib import Path
import json, math, re, subprocess, sys, csv, ast
from scipy.constants import mu_0
import fitz
ROOT=Path(__file__).resolve().parent.parent
src=ROOT/'src';F=ROOT/'figures';R=ROOT/'results'
checks={}; missing=[]
for p in src.rglob('*.tex'):
 text=p.read_text(errors='replace')
 for item in re.findall(r'\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}',text):
  if '#' in item: continue  # argument of a graphics macro, checked at invocation
  if not (p.parent/item).exists(): missing.append((str(p),item))
checks['latex_figure_files_missing']=missing
checks['latex_number_of_tex_sources']=len(list(src.rglob('*.tex')))
checks['python_scripts']=len(list(src.rglob('*.py')))
broken_python=[]
for p in src.rglob('*.py'):
 try:ast.parse(p.read_text(encoding='utf-8',errors='replace'))
 except SyntaxError as e:broken_python.append(str(p))
checks['python_syntax_failures']=broken_python
checks['vector_figures_count']=len(list(F.glob('*.pdf')))
corrupt_pdfs=[]
for p in list(F.glob('*.pdf'))+[ROOT/'paper.pdf',ROOT/'assets/atlas_pages.pdf']:
 try:
  d=fitz.open(p)
  if len(d)<1:corrupt_pdfs.append(str(p))
  d.close()
 except Exception:corrupt_pdfs.append(str(p))
checks['corrupt_pdf_files']=corrupt_pdfs
with open(R/'R29_ENGINEERING_CHECKS.json') as f:d=json.load(f)
c=d['coil'];mu=mu_0*(4/5)**1.5*c['turns_per_coil']*c['current_A']/c['radius_m']
checks['coil_B0_formula_relative_disagreement']=abs(mu/c['ideal_B_center_T']-1)
checks['coil_power_I2R_error']=abs(c['nominal_power_W']-c['current_A']**2*c['nominal_series_resistance_ohm'])
checks['coil_B_roi_pct']=c['roi_max_Bz_rel_deviation_quadrature']*100
# delta polynomial identity analytical regression
I=1.1e-5; r=.237; off=.2e-6; a=.3e-6;b=.04e-6;t=.04
v1=I*r+off-a*t+b*t*t;v2=-I*r+off;v3=I*r+off+a*t+b*t*t
checks['delta_polynomial_error']=abs((v1-2*v2+v3)/(4*I)-r-b*t*t/(2*I))
checks['pdf_paper_pages']=len(fitz.open(ROOT/'paper.pdf'))
checks['pdf_atlas_pages']=len(fitz.open(ROOT/'assets/atlas_pages.pdf'))
checks['ready_for_material_fabrication']=False
checks['reason']='No CIF/POSCAR, no identified ambient-pressure 300 K material, no physical transport and Meissner evidence.'
status=not(missing or broken_python or corrupt_pdfs or checks['coil_B0_formula_relative_disagreement']>1e-11 or checks['coil_power_I2R_error']>1e-11 or checks['delta_polynomial_error']>1e-11)
checks['STRUCTURAL_QA_PASS']=status
(R/'R29_VALIDATION.json').write_text(json.dumps(checks,indent=2))
print(json.dumps(checks,indent=2))
if not status:raise SystemExit(1)
