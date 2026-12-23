#!/usr/bin/env python3
"""Check recorded integer aggregates against independent archived R4 and exact bounds."""
import json,hashlib,csv,math
from fractions import Fraction as F
from pathlib import Path
p=Path(__file__).resolve().parents[1]/'data'
d=json.loads((p/'r5_github_results.json').read_text()); a=json.loads((p/'r4_experimental_aggregates.json').read_text())
assert d['ion51_setting_labels_sha256']==hashlib.sha256(json.dumps(list(range(1,201))).encode()).hexdigest()
n51=0
for t,blocks,n,ones,n200,n250,n300 in d['ion51']:
    assert n200+n250+n300==200 and n==200*n200+250*n250+300*n300==2500*blocks
    assert 0<=ones<=51*n;n51+=n
assert n51==455000
n10=0
for k,v in d['ion10'].items():
    assert v['files']==200 and len(v['ones'])==21
    assert all(0<=x<=10*v['shots_per_time'] for x in v['ones'])
    n10+=len(v['ones'])*v['shots_per_time']
assert n10==1688400
for i,(h,b,s,q) in enumerate(zip(d['neel_charge_hist'],d['neel_outside_by_batch'],d['neel_r4_sums'],d['neel_outside_counts'])):
    assert sum(h.values())==1000 and 1000-h['26']==q and len(b)==20 and sum(b)==q
    assert all(0<=v<=50 for v in b)
    assert sum((51-2*int(k))*v for k,v in h.items())==s[1]
    assert s==a['rows'][i][2:]
# Hoeffding for bounded [0,1] scores; 11 simultaneous times. Exact exp lower by Taylor partial sum.
for n,r in [(1000,F(63,1000)),(20,F(44,100))]:
    x=2*n*r*r
    e_lower=sum((x**k/F(math.factorial(k)) for k in range(31)),F(0))
    assert e_lower>2200 # 22 exp(-x) < 0.01
with (p/'r5_neel_sector.csv').open('w') as f:
    w=csv.writer(f); w.writerow(['time_ms','shots','outside_sector_count','recorded_fraction','shot_common_mean_99_lower_if_valid','shot_common_mean_99_upper_if_valid','batch_independent_99_lower_if_valid','batch_independent_99_upper_if_valid'])
    for i,n in enumerate(d['neel_outside_counts']):
        q=F(n,1000);bounds=[max(F(0),q-r) if low else min(F(1),q+r) for r in [F(63,1000),F(44,100)] for low in [True,False]]
        w.writerow([i,1000,n,float(q),*map(float,bounds)])
out={'learning_51_shots':n51,'learning_10_shots':n10,'neel_shots':11000,'total_raw_records':n51+n10+11000,'independent_r4_score_matches':55,'neel_batch_sum_checks':220,'sector_hist_time_checks':11,'conditional_simultaneous_99_radii':{'independent_shots_or_common_conditional_means':'0.063','independent_batches':'0.44'},'outside_t0':'0.300','outside_t10':'0.644','observed_increase':'0.344','scope':'Physical attribution and sampling conditions not inferred.'}
(p/'r5_github_replay_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
