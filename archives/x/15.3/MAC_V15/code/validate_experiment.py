#!/usr/bin/env python3
"""Prospective four-arm experiment intake; no experimental data are bundled.
Expected channel amounts are all on the same limiting-reactant equivalent basis.
The paired t interval assumes independent, approximately normal block contrasts.
It does not include systematic bias, which must be bounded separately.
"""
import argparse,csv,json,math
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import t

def analyze(rows,ledger_tol=.02):
    blocks=defaultdict(dict); failures=[]; records=[]
    for i,row in enumerate(rows,2):
        block=row['block_id'].strip(); arm=(int(row['magnetic_on']),int(row['acoustic_on']))
        if not block or arm not in {(0,0),(1,0),(0,1),(1,1)}: raise ValueError(f'invalid block or arm at line {i}')
        if arm in blocks[block]: raise ValueError(f'duplicate arm in block {block}')
        feed=float(row['feed_equiv_mol']); v=np.array([float(row[k]) for k in ['target_equiv_mol','undesired_equiv_mol','escape_equiv_mol','unreacted_equiv_mol']]);
        u=float(row['target_recovery_uncertainty_mol'])
        if not np.isfinite([feed,*v,u]).all() or feed<=0 or np.any(v<0) or u<0: raise ValueError(f'invalid amounts at line {i}')
        y,q,e,n=v/feed; residual=1-(y+q+e+n)
        if abs(residual)>ledger_tol: failures.append(dict(block=block,arm=arm,ledger_residual=float(residual)))
        records.append(dict(block=block,arm=arm,Y=float(y),S=float(y/(y+q)) if y+q>0 else None,ledger_residual=float(residual),reported_target_uncertainty=float(u/feed)))
        blocks[block][arm]=(float(y),float(u/feed))
    if not blocks:return {'status':'NO_MEASUREMENTS','records':0}
    contrast=[]; bound=[]
    for b,arms in blocks.items():
        if len(arms)!=4: raise ValueError(f'incomplete factorial block {b}')
        contrast.append(arms[(1,1)][0]-arms[(1,0)][0]-arms[(0,1)][0]+arms[(0,0)][0]); bound.append(sum(x[1] for x in arms.values()))
    mean=float(np.mean(contrast)); ci=None
    if len(contrast)>1:
        d=float(t.ppf(.975,len(contrast)-1)*np.std(contrast,ddof=1)/np.sqrt(len(contrast))); ci=[mean-d,mean+d]
    return dict(status='LEDGER_FLAG' if failures else 'INTAKE_ONLY',blocks=len(blocks),records=records,ledger_flags=failures,interaction_mean=mean,interaction_paired_t95=ci,mean_reported_target_uncertainty_sum=float(np.mean(bound)),notes='Uncertainty sum is a sensitivity budget only unless supplied uncertainties are validated deterministic bounds; t interval excludes systematic bias. No certification without independent calibration and all acceptance gates.')

def selftest():
    def row(block,m,a,y):return dict(block_id=str(block),magnetic_on=str(m),acoustic_on=str(a),feed_equiv_mol='1',target_equiv_mol=str(y),undesired_equiv_mol=str(1-y),escape_equiv_mol='0',unreacted_equiv_mol='0',target_recovery_uncertainty_mol='.001')
    z=analyze([row(b,m,a,y) for b in [1,2,3] for m,a,y in [(0,0,.5),(1,0,.7),(0,1,.6),(1,1,.9)]])
    assert abs(z['interaction_mean']-.1)<1e-12 and z['status']=='INTAKE_ONLY'
    print('PASS: synthetic intake unit test; not an experiment')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('csvfile',nargs='?');p.add_argument('--self-test',action='store_true');p.add_argument('--ledger-tol',type=float,default=.02);a=p.parse_args()
    if a.self_test:selftest()
    elif a.csvfile:
        with open(a.csvfile,newline='') as f: print(json.dumps(analyze(list(csv.DictReader(f)),a.ledger_tol),indent=2))
    else:p.error('provide a CSV or --self-test')
