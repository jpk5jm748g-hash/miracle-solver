"""Global control gap certificate for the finite illustrative CTMC.
All arithmetic used for the certificate is exact rational; not physical kinetic calibration.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import product_reactor_v5 as m
ROOT=Path(__file__).resolve().parents[1]

def out(q,upper,d=18):
    den=10**d; n,r=divmod(q.numerator*den,q.denominator);n+=int(upper and r!=0);return f'{n//den}.{n%den:0{d}d}'

def main():
    ref=m.matrix(1,1);alt=[m.matrix(b,a) for b,a in [(0,0),(1,0),(0,1)]]
    v=[int(i==m.P) for i in range(m.N)]; scale=1
    el,eh=m.exp_pos_bounds(m.Z,m.K); p=F(1);partial=F(0);gap=F(0);maxg=F(0);first=None
    for n in range(m.K+1):
        nv=[sum(q*v[j] for j,q in row.items()) for row in ref]
        g=max(0,max(sum(q*v[j] for j,q in row.items())-nv[i] for rows in alt for i,row in enumerate(rows)))
        g=F(g,scale*m.LAM)
        if g>0 and first is None:first=n
        maxg=max(maxg,g);partial+=p
        # integral over z=0..Z of Pois_n(z) = P(Pois(Z)>n)
        gap+=g*(1-partial/eh)
        v=nv;scale*=m.LAM;p*=m.Z/(n+1)
    gap+=m.Z*(1-el/eh) # n>K: each one-step difference at most 1
    rr=json.loads((ROOT/'results/product_reactor_v5.json').read_text());lo,hi=map(F,rr['arms'][-1]['intervals']['recovered']);upper=min(F(1),hi+gap)
    ans=dict(scope='finite constructed rate graph, arbitrary measurable state/time dependent b,a in [0,1]; not a real reaction optimum',first_nonzero_step=first,step_max_gap=out(maxg,True),control_gap_upper=out(gap,True),global_optimum_interval=[out(lo,False),out(upper,True)],reference_interval=[out(lo,False),out(hi,True)])
    (ROOT/'results/control_optimum_v5.json').write_text(json.dumps(ans,indent=2));print(json.dumps(ans,indent=2))
if __name__=='__main__':main()
