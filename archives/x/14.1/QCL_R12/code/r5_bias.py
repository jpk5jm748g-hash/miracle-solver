"""Epitaxial/bias screen in the R3 secular envelope model, with corrected roughness."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json,copy,numpy as np
from concurrent.futures import ProcessPoolExecutor
from r3 import CFG,solve,D
import r4_feedback
base=copy.deepcopy(CFG['midIR'])
def run(item):
    field,idx,delta,dx=item
    CFG['midIR']=copy.deepcopy(base);c=CFG['midIR'];c['field']=field;c['th']=np.array(c['th'],float)
    if idx>=0:
        c['th'][idx]+=delta;c['th'][(idx+2)%len(c['th'])]-=delta
    try:
        a=solve('midIR',300,dx,7,12);a.update(field_eV_nm=field,layer_index=idx,delta_nm=delta,layers_nm=c['th'].tolist());return a
    except Exception as exc:return dict(field_eV_nm=field,layer_index=idx,delta_nm=delta,dx_nm=dx,error=repr(exc))
if __name__=='__main__':
    jobs=[(f,-1,0,.1) for f in [.0075,.008,.0085,.009,.0095,.010]]+[(.007,i,s,.1) for i in [1,3,5,7] for s in [-.3,.3]]
    out=[]
    with ProcessPoolExecutor(max_workers=4) as p:
        for a in p.map(run,jobs):
            out.append(a);(D/'r5_bias.json').write_text(json.dumps(out,indent=2));print({k:a.get(k) for k in ['field_eV_nm','layer_index','delta_nm','peak_margin_cm','match_min','J_kAcm2','poisson_defect_V','error']},flush=True)
