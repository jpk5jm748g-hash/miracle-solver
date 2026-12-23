#!/usr/bin/env python3
"""Summarize completed nominal local runs; no certified joint error is inferred."""
import json,csv,glob
from pathlib import Path
P=Path(__file__).resolve().parent
runs=[json.load(open(f)) for f in glob.glob(str(P/'r10_fast_qnd_t*_L26_J5_dt0.5_K5.json'))];runs.sort(key=lambda x:x['tone']);assert [r['tone'] for r in runs]==list(range(1,13))
rows=[]
for r in runs:
 rows.append(dict(tone=r['tone'],ground_error=r['tail_end_branch_error'][0],excited_error=r['tail_end_branch_error'][1],max_cutoff_integral=max(r['cutoff_residual_trapezoid']),trace_defect=r['trace_defect'],max_photon_sample=max(r['max_sample_photons'])))
with open(P/'r10_local_readout_summary.csv','w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
b=json.load(open(P/'r10_bounds.json'))['protocol'][0];p=4*sum(max(r['tail_end_branch_error']) for r in runs)
res=dict(completed=12,dimension=125,step_ns=.5,nominal_48bit_branch_sum=p,max_cutoff_integral=max(r['max_cutoff_integral'] for r in rows),max_branch_error=max(max(r['ground_error'],r['excited_error']) for r in rows),max_trace_defect=max(r['trace_defect'] for r in rows),gate_decoder_plus_nominal_local_sum=b['gate_only_error']+b['decoder_error']+p,scope='Floating local isolated-filter finite model. Sum is diagnostic only, not a bound for the common-bus quantum instrument.')
f=P/'r10_fast_qnd_t1_L26_J5_dt0.25_K5.json'
if f.exists():
 d=json.load(open(f));res['tone1_refined']=dict(dt_ns=.25,tail_end_branch_error=d['tail_end_branch_error'],cutoff_residual_trapezoid=d['cutoff_residual_trapezoid'],trace_defect=d['trace_defect'],excited_endpoint_abs_change=abs(d['tail_end_branch_error'][1]-runs[0]['tail_end_branch_error'][1]))
(P/'r10_local_readout_summary.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
