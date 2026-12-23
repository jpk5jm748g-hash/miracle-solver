"""Exact arithmetic postprocessing of V4 continuum enclosures.
The monotonicity/inertia argument is proved in the manuscript.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json,csv
P=Path(__file__).resolve().parent
D=10**9

def sqrt_floor(x):
    assert x>=0
    return isqrt((x.numerator*D*D)//x.denominator)

def dec(n):
    return f'{n//D}.{n%D:09d}'

def main():
    data=json.loads((P/'mode_cert_results_v4.json').read_text())
    rows=[]
    for R in (20,40,80):
        K=next(x for x in data if x['R']==R and x['sector']==-1)
        A=next(x for x in data if x['R']==R and x['sector']==-2)
        k=F(K['k']); s=k*k
        kl,ku=F(K['lo_exact']),F(K['hi_exact'])
        al,au=F(A['lo_exact']),F(A['hi_exact'])
        left=s-max(F(0),ku-al/2); right=s+max(F(0),au/2-kl)
        assert 0<left<=s<=right
        assert ku-(s-left)<=al/2 or left==s
        assert kl+(right-s)>=au/2 or right==s
        lo=sqrt_floor(left); hi=sqrt_floor(right)+1
        assert 0<F(lo,D)**2<=left<=right<=F(hi,D)**2
        row=dict(R=R,k_lower=dec(lo),k_upper=dec(hi),s_lower_exact=str(left),s_upper_exact=str(right),acoustic_lo_exact=str(al),acoustic_hi_exact=str(au))
        rows.append(row);print(R,row['k_lower'],row['k_upper'])
    (P/'resonance_v5.json').write_text(json.dumps(rows,indent=2)+'\n')
    with (P/'resonance_v5.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=['R','k_lower','k_upper']);w.writeheader();w.writerows({k:r[k] for k in w.fieldnames} for r in rows)
if __name__=='__main__':main()
