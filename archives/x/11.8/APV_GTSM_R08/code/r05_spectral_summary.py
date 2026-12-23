"""Summarize original external EOM outputs against NIST (spin-free p centroid)."""
from pathlib import Path
import json, numpy as np
root=Path(__file__).resolve().parents[1]
ref_cm={'6s':0,'7s':18535.529,'6p':(2*11178.2686+4*11732.3079)/6,'7p':(2*21765.35+4*21946.396)/6}
conv=219474.6313632;ion=31406.46766
ref={k:(x-ion)/conv for k,x in ref_cm.items()}
rows=[]
for f in sorted((root/'data').glob('cs-ea*frozen*-github.json')):
    d=json.loads(f.read_text()); roots=d['targeted']; assert all(z['converged'] and abs(z['imag'])<1e-8 for z in roots)
    s=sorted(z['energy_Eh'] for z in roots if z['l_weights'][0]>.99);p=sorted(z['energy_Eh'] for z in roots if z['l_weights'][1]>.99)
    assert len(s)==2 and all(x<0 for x in s)
    e=dict(zip(['6s','7s'],s))
    if p:
        assert len(p)==6 and all(x<0 for x in p)
        e.update({'6p':float(np.mean(p[:3])),'7p':float(np.mean(p[3:]))})
    exc={k:v-e['6s'] for k,v in e.items() if k!='6s'}
    err={k:(v/(ref_cm[k]/conv)-1)*100 for k,v in exc.items()}
    rows.append(dict(file=f.name,active_core_electrons=54-2*d['frozen'],binding_Eh=e,excitation_Eh=exc,excitation_rel_error_percent=err,ionization_rel_error_percent=(s[0]/ref['6s']-1)*100,max_eom_residual=max(z['residual'] for z in roots),max_p_multiplet_spread=max(p[2]-p[0],p[5]-p[3]) if p else None))
print(json.dumps({'NIST_binding_Eh':ref,'NIST_level_cm_inv':ref_cm,'rows':rows},indent=2))
