from fractions import Fraction
from itertools import combinations
import json
checks=0
for n in range(1,11):
 for k in range(1,n+1):
  supports=[sum(1<<i for i in s) for s in combinations(range(n),k)]
  vals=[Fraction(sum(bool(s&x) for s in supports),len(supports)) for x in range(1,1<<n)]
  assert min(vals)==Fraction(k,n)
  checks+=len(vals)
print(json.dumps({'exact_syndrome_checks':checks,'status':'PASS','scope':'independent Z generators; analytic theorem covers arbitrary stabilizers'}))
