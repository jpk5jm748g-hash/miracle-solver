"""Exact rational zero-temperature anharmonic oscillator enclosures.
H=p^2/2+k*x^2/2+g*x^4, hbar=m=1. This is a benchmark, not a material.
For rational positive w and g>0, lower(w)=w/2-(max(w*w-k,0)**2)/(16*g),
upper(w)=w/4+k/(4*w)+3*g/(4*w*w). All arithmetic is rational.
"""
from fractions import Fraction as Q
import json
from pathlib import Path

def bounds(k,g):
    freqs=[Q(i,1000) for i in range(1,5001)]
    lo,wlo=max((w/2-max(w*w-k,0)**2/(16*g),w) for w in freqs)
    hi,whi=min((w/4+k/(4*w)+3*g/(4*w*w),w) for w in freqs)
    assert lo<=hi
    return dict(k=str(k),g=str(g),lower=str(lo),upper=str(hi),width=str(hi-lo),
                omega_lower=str(wlo),omega_upper=str(whi),lower_float=float(lo),upper_float=float(hi),width_float=float(hi-lo))

if __name__=='__main__':
    rows=[bounds(k,g) for k in [Q(1),Q(2),Q(4)] for g in [Q(1,100),Q(1,10),Q(1),Q(2)]]
    # Verify two robust phase-ordering examples with exact interval endpoints.
    a,b=rows[0],rows[1]
    assert Q(b['lower'])>Q(a['upper'])
    out=dict(model='dimensionless quantum quartic oscillator',grid='w=i/1000, i=1..5000',rows=rows,
             rigorous_ordering='For k=1, g=0.1 ground energy exceeds g=0.01 ground energy by at least '+str(Q(b['lower'])-Q(a['upper'])))
    Path(__file__).with_name('nuclear_bounds.json').write_text(json.dumps(out,indent=2)+'\n')
    for r in rows: print(r['k'],r['g'],f"[{r['lower_float']:.9f}, {r['upper_float']:.9f}]",f"width {r['width_float']:.9f}")
