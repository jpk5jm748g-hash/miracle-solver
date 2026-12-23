"""Verify archived remote aggregate arithmetic and exact conditional radius, not raw shots."""
import csv,json,math
from fractions import Fraction as F
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data';d=json.loads((D/'r4_experimental_aggregates.json').read_text()); q=json.loads((D/'r4_deepnote_provenance.json').read_text())['runs'][0]['qutip']; assert d['shots']==11000 and d['n_ions']==51
assert len(d['rows'])==11 and len(d['batch_staggered_sums'])==11
r=F(137,1000); a=1000*r*r/2; assert sum(a**i/math.factorial(i) for i in range(41))>11000
assert max(abs(x-y) for x,y in zip(q['values'],q['scipy']))==q['max_abs_error']
with (D/'r4_experimental_means.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['time_ms','shots','staggered_exact','magnetization_per_ion_exact','center_Z_exact','nearest_neighbor_ZZ_exact','exact_neel_fraction','conditional_99pct_staggered_lo','conditional_99pct_staggered_hi'])
    for t,row in enumerate(d['rows']):
        ms,n,s,m,c,b,p=row;assert ms==t and n==1000
        batches=d['batch_staggered_sums'][t];assert len(batches)==20 and sum(batches)==s and all(-2550<=x<=2550 and x%2==0 for x in batches)
        assert abs(s)<=51*n and abs(m)<=51*n and abs(c)<=n and abs(b)<=50*n and 0<=p<=n
        M=F(s,51*n);w.writerow([t,n,str(M),str(F(m,51*n)),str(F(c,n)),str(F(b,50*n)),str(F(p,n)),str(max(-1,M-r)),str(min(1,M+r))])
print('220 batch subtotal checks, 11 time rows, 11 QuTiP output pairs and exact conditional radius 137/1000: PASS (remote aggregate consistency only).')
