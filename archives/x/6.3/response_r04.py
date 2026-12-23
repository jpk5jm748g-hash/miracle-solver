#!/usr/bin/env python3
"""Independent rational response enclosures, energy-to-frequency and mass audit."""
import json
from pathlib import Path
from fractions import Fraction as F
from hylleraas_cert import floor12,ceil12

def enc(L,U):return [str(floor12(L)),str(ceil12(U))]
out=[]; HZ=F('6579683920500000'); M=F('7294.29954171')
for a in json.loads(Path('observables_r04_results.json').read_text()):
    Dlo,Dhi=map(F,a['D_exact']);lo,hi=map(F,a['current_norm_squared']);m=F(a['TRK_inverse_moment']); gap=F(a['dipole_gap_lower']);
    vals=[]
    for k in (1,10,100,1000):
        # G(k) = integral lambda/(lambda+k) dmu. Use Jensen and gap.
        gl=max(lo*lo/(lo+k*m),lo*gap/(gap+k));gu=Dhi*hi/(Dhi+k*hi)
        assert 0<=gl<=gu
        vals.append({'k':k,'G_interval':enc(gl,gu)})
    energy=json.loads(Path(a['file']).read_text());L,U=F(energy['lower']),F(energy['upper']); rec={'file':a['file'],'response':vals}
    if a['mass']!='infinite':
        threshold=-2*M/(M+1);freq=HZ/F(10**6)
        rec['ionization_MHz']=enc((threshold-U)*freq,(threshold-L)*freq)
        rec['width_MHz']=str(ceil12((U-L)*freq));rec['width_to_0.4772_MHz_ratio']=str(ceil12((U-L)*freq/F('.4772')))
        # Rounding model only: input mass +/- half of last decimal place.
        dM=F(1,2*10**8);etaerr=1/(M-dM)-1/M
        rec['mass_rounding_energy_Ha_upper']=str(ceil12(etaerr*(5 if a['parity'] else 8)))
        rec['mass_rounding_energy_Ha_exact_bound']=str(etaerr*(5 if a['parity'] else 8))
    out.append(rec)
Path('response_r04_results.json').write_text(json.dumps(out,indent=2)+'\n')
for r in out:print(r['file'],r.get('width_MHz'),r.get('width_to_0.4772_MHz_ratio'),r['response'][0])
