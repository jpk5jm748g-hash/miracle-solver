"""Improved-domain calculations and frozen-transport saturation/export."""
import json
from pathlib import Path
from r3 import *
# Run high-domain cases and explicit same-layer simultaneous corner tests.
if __name__=='__main__':
    path=D/'r3_transport.json';data=json.loads(path.read_text())
    for tag,T,dx,M,nq in [('midIR',300,.05,7,24),('THz',77,.05,9,24),('THz',150,.05,9,24),('THz',261,.05,9,24),('THz',300,.05,9,24),('THz',261,.025,9,32)]:
        v=solve(tag,T,dx,M,nq);data.append(v);path.write_text(json.dumps(data,indent=2));print({k:v[k] for k in ['tag','T_K','dx_nm','periods','nstates','poisson_defect_V','match_min','match_rms_meV','J_kAcm2','chosen','peak_margin_cm']},flush=True)
