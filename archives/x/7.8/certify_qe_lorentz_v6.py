#!/usr/bin/env python3
"""V4 enclosure with fixed rounded DFPT inputs; damping assumed, not measured."""
import json,sys
from pathlib import Path
import certify_qs_v4 as q
from advance_v6 import read_qe
I=q.I; iv=q.iv
rows=read_qe(); cut=int(sys.argv[1]) if len(sys.argv)>1 else 80
r=next(r for r in rows if r['cut_Ry']==cut)
e=I('1.602176634e-19'); eps0=I('8.8541878128e-12'); amu=I('1.66053906660e-27'); c=I(299792458)
mu=I('28.085')*I('12.011')/(I('28.085')+I('12.011'))*amu;V=I('4.3596e-10')**3/4
q.eps=I(str(r['eps_inf']));q.t=(2*iv.pi*c*100*I(str(r['raw_TO_cm_inv']))/q.Om)**2
q.S=(I(str(r['zstar_asr']))*e)**2/(eps0*V*mu*q.Om**2);q.a=q.eps+1;q.b=q.eps-1;q.ss=q.t+q.S/q.a
q.R=q.b/q.a+(2*q.S/q.a**2)/(q.gam*iv.sqrt(q.ss-q.gam**2/4))
ans={'scope':'fixed local electrostatic Lorentz model defined by rounded DFPT output; assumed 9e11 rad/s damping; no DFPT discretization/material uncertainty or nonlocal correction', 'cut_Ry':cut,'eps_inf':r['eps_inf'],'TO_cm_inv':r['raw_TO_cm_inv'],'Zstar':r['zstar_asr'],'S_rad2_s2':str(q.S*q.Om**2),'certificates':[]}
for n in map(int,sys.argv[2:] or ['1','2','4']):
 row=q.enclose(n);ans['certificates'].append(row);print(json.dumps(row),flush=True)
Path(__file__).with_name(f'qe_lorentz_{cut}_certificate.json').write_text(json.dumps(ans,indent=2)+'\n')
