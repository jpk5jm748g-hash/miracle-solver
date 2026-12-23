"""Exact zero-field rate thresholds for the inherited one-sided spin model.
No rate in this file is a measured chemical rate or proposed operating condition.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
sectors=[]
for j2 in range(1,10,2):
    j=F(j2,2);m=(9-j2)//2;mult=comb(9,m)-(comb(9,m-1) if m else 0)
    sectors.append((F(mult*(j2+1),512),4*j*(j+1)/(2*j+1)**2,(2*j+1)/2))
def ys(k):return 1-sum(w*a/2*om**2/(k*k+om**2) for w,a,om in sectors)
assert ys(F(1))==F(17623,28288)
# The function increases strictly for k>0. Each threshold is bracketed by exact comparisons.
rows=[]
for delta in [F(1,100),F(1,1000),F(1,10000),F(1,1000000)]:
    target=1-delta;a=F(0);b=F(1)
    while ys(b)<target:b*=2
    for _ in range(64):
        c=(a+b)/2
        if ys(c)<target:a=c
        else:b=c
    assert ys(a)<target<=ys(b)
    rows.append({'target':str(target),'required_k_over_A_lower_exact':str(a),'required_k_over_A_upper_exact':str(b),'required_k_over_A_approx':float((a+b)/2),'bracket_width':float(b-a)})
# Product factor and finite time certificates distinguish what must change.
cert=json.loads((root/'results/transport_certificate_v14.json').read_text())
result={'model':'equal-rate nine-proton, zero magnetic field; k/|A| dimensionless; no claim of rate attainability', 'exact_thresholds':rows,'fixed_capture_ceiling_even_if_spin_perfect':0.7,'fixed_600s_conversion_upper_even_if_all_later_channels_perfect':cert['uniform_phase_conversion_upper_enclosure'],'fixed_k_spin_ceiling_even_if_capture_perfect':'17623/28288','physical_field_response_falsification':'If a matched measurement increases by Delta>0 between zero and positive field in the certified interval, any uniform absolute prediction-error envelope for this monotone model is at least Delta/2. Published low-field increase alone does not specify Delta for this design.'}
(root/'results/reaction_requirements_v14.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
