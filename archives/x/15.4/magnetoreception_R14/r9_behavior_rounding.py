"""Can duration rounding explain the percentage-file discrepancies?
Uses previously audited public source values, not new animal data.
Explicit hypothesis: durations independently rounded to 0.01 s; percentages
are 100*(rewarded/unrewarded-1), rounded to printed decimal places.
"""
import csv,json
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
rows=[]
for a in csv.DictReader(open('r6_percent_crosscheck.csv')):
    r,u,p=map(F,[a['rewarded'],a['unrewarded'],a['source_percent']]);e=F(1,200)
    assert r>=e and u>e
    n=len(a['source_percent'].split('.')[1]) if '.' in a['source_percent'] else 0
    ep=F(1,2*10**n)
    lo=100*((r-e)/(u+e)-1);hi=100*((r+e)/(u-e)-1)
    gap=max(F(0),lo-(p+ep),(p-ep)-hi)
    rows.append(dict(id=a['id'],cohort=a['cohort'],source_percent=float(p),compatible_low=float(lo),compatible_high=float(hi),minimum_discrepancy_pp=float(gap),gap_exact=f'{gap.numerator}/{gap.denominator}',incompatible=gap>0))
with open('r9_behavior_rounding.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
out={'rows':len(rows),'incompatible':sum(r['incompatible'] for r in rows),'cohort_counts':dict(Counter(r['cohort'] for r in rows if r['incompatible'])),'sign_mismatches':sum((r['source_percent']<0 and r['compatible_low']>0) or (r['source_percent']>0 and r['compatible_high']<0) for r in rows),'max_gap_pp':max(r['minimum_discrepancy_pp'] for r in rows),'interpretation':'Incompatibility rules out ordinary rounding under the stated percentage formula, not alternate aggregation, version mismatch, or source error.'}
Path('r9_behavior_rounding.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
