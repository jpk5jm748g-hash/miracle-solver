"""Exact null distribution from reported aggregate statistics, not animal-level raw data.
Mackiewicz et al. J Exp Biol 228, jeb251243 (2025), Fig. 2.
No tied absolute ranks or zero differences assumed in this distribution calculation.
"""
import json
from pathlib import Path
n=16; total=n*(n+1)//2; c=[1]+[0]*total
for r in range(1,n+1):
    for k in range(total,r-1,-1): c[k]+=c[k-r]
assert sum(c)==2**n
cases=[('pulse_vs_no_pulse',8,1,.000382),('sham_vs_no_pulse',70,1,.55),('sham_vs_pulse',120,2,.00516)]
rows=[]
for name,w,sides,reported in cases:
    p=(sum(c[:w+1]) if sides==1 else min(2**n,2*sum(c[:min(w,total-w)+1])))/2**n
    rows.append(dict(comparison=name,n=n,W=w,sides=sides,p_exact=p,p_published=reported))
    assert abs(p-reported)<=max(.005*reported,5e-7)
Path(__file__).with_name('observation_check.json').write_text(json.dumps(rows,indent=2)+'\n')
print(json.dumps(rows,indent=2))
