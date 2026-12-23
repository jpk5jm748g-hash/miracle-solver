"""Recalculate a published public-health count and test a generic interval lemma.
No nuclear parameters, material model, simulation or raw monitoring data.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
import json
from pathlib import Path

n, k = 14503, 299  # Ravalli et al. (2022), Table 1 and summary
p = F(k, n)
assert F(205,100) <= 100*p < F(215,100)  # rounds to 2.1% to one decimal
with localcontext() as ctx:
    ctx.prec = 35
    pct = str(Decimal(100*k)/Decimal(n))
# Synthetic dimensionless interval test (not an environmental dataset).
# For each product of closed intervals, the all-lower and all-upper
# endpoints attain the exact minimum and maximum counts respectively.
ints = tuple(combinations_with_replacement(range(5), 2))
threshold = 2
cases = 0
for box in product(ints, repeat=3):
    lo = sum(a > threshold for a,b in box)
    hi = sum(b > threshold for a,b in box)
    counts = [sum(v > threshold for v in x) for x in product(*(range(a,b+1) for a,b in box))]
    assert (min(counts),max(counts)) == (lo,hi)
    assert set(counts) == set(range(lo,hi+1))
    cases += 1
result = {'scope':'Published aggregate arithmetic and synthetic generic interval regression; no raw-data reanalysis',
          'published_study_period':'2000-2011', 'systems':n,'systems_above_threshold':k,
          'exact_fraction':str(p),'percent':pct,'rounded_percent_one_decimal':'2.1',
          'synthetic_interval_boxes_checked':cases,'result':'PASS'}
print(json.dumps(result, indent=2))
