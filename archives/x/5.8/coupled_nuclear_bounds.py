"""Exact rational certificates for a genuinely coupled quartic two-mode model.
H=-Delta/2 + (k1*x^2+k2*y^2)/2 + g1*x^4+g2*y^4+h*x^2*y^2.
No physical material parameters; atomic-like dimensionless units hbar=m1=m2=1.
Lower comparison: complete square in z=(x^2,y^2) over R^2, or use d>=0.
Upper: normalized product harmonic Gaussian ground state.
"""
from fractions import Fraction as Q
from pathlib import Path
import json


def bound(k1,k2,g1,g2,h):
    c=h/2
    det=g1*g2-c*c
    assert g1>0 and g2>0 and det>0
    lo=None; hi=None
    # All computations exactly rational; select feasible trial frequencies.
    freqs=[Q(i,40) for i in range(20,121)]
    for w1 in freqs:
        for w2 in freqs:
            b1=(k1-w1*w1)/2; b2=(k2-w2*w2)/2
            # z^T Q z+b^T z >= -1/4 b^T Q^{-1} b.
            penalty=(g2*b1*b1-2*c*b1*b2+g1*b2*b2)/(4*det)
            l=(w1+w2)/2-penalty
            # Nonnegative multipliers d yield (b-d)^T z <= b^T z on z>=0.
            # In particular, remove positive b_i to improve the lower bound.
            d1=min(b1,Q(0)); d2=min(b2,Q(0))
            l=max(l,(w1+w2)/2-(g2*d1*d1-2*c*d1*d2+g1*d2*d2)/(4*det))
            u=w1/4+w2/4+k1/(4*w1)+k2/(4*w2)+3*g1/(4*w1*w1)+3*g2/(4*w2*w2)+h/(4*w1*w2)
            if lo is None or l>lo[0]: lo=(l,w1,w2)
            if hi is None or u<hi[0]: hi=(u,w1,w2)
    assert lo[0]<=hi[0]
    return dict(k1=str(k1),k2=str(k2),g1=str(g1),g2=str(g2),h=str(h),
        lower=str(lo[0]),upper=str(hi[0]),lower_omega=list(map(str,lo[1:])),upper_omega=list(map(str,hi[1:])),
        lower_float=float(lo[0]),upper_float=float(hi[0]))


def main():
    rows=[bound(Q(1),Q(2),Q(1,10),Q(1,5),h) for h in [Q(-1,5),Q(-1,10),Q(0),Q(1,10),Q(1,5)]]
    assert len(rows)==5
    # True energies are nondecreasing in h by pointwise form ordering, not by interval overlap.
    result=dict(model='two-mode biquadratic quantum oscillator',grid='i/40, i=20..120 in each dimension',trials_per_case=10201,rows=rows)
    Path(__file__).with_name('coupled_nuclear_bounds.json').write_text(json.dumps(result,indent=2)+'\n')
    for r in rows: print(r['h'],f"[{r['lower_float']:.9f}, {r['upper_float']:.9f}]")
if __name__=='__main__': main()
