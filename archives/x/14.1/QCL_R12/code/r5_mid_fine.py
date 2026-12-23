"""Re-evaluate stimulated mid-IR candidates on 0.05 nm mesh; 0.95 ladder-quality screen."""
from r5_mid import *
if __name__=='__main__':
    data=json.loads((D/'r5_mid_dark.json').read_text());sel=[r for r in data if r.get('field_eV_nm')==.009 and r.get('ns_m2') in [8e14,9e14] and r.get('dx_nm',1)<.075 and r.get('peak_margin_cm',0)>0 and r.get('match_min',0)>.95]
    with ProcessPoolExecutor(max_workers=2) as p: rows=list(p.map(stimulated,sel))
    (D/'r5_mid_fine.json').write_text(json.dumps(rows,indent=2));print(rows,flush=True)
