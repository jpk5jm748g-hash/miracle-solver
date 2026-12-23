"""Bias search on the R3 secular model. No full NEGF or manufacturing claim."""
import json
from r3 import CFG,solve,D
from concurrent.futures import ProcessPoolExecutor

def work(x):
    field,dx,M,nq=x
    CFG['midIR']['field']=field
    try:
        v=solve('midIR',300,dx,M,nq); v['field_eV_nm']=field
        return v
    except Exception as ex: return dict(field_eV_nm=field,dx_nm=dx,periods=M,error=str(ex))
if __name__=='__main__':
    xs=[(f,.1,7,12) for f in [.0035,.004,.0045,.005,.0055,.006,.0065,.007]]
    a=[]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for v in pool.map(work,xs):
            a.append(v); print(v.get('field_eV_nm'),v.get('chosen'),v.get('peak_margin_cm'),v.get('error'),flush=True)
            (D/'r4_bias.json').write_text(json.dumps(a,indent=2))
