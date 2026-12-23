"""Exact lower bound from reference-coherence witness for arbitrary decoder.
G=diag(0,1,2,...), mean E=1, error <=.01. No bypass and fixed decoder.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
P=Path(__file__).parent; E=F(1); eps=F(1,100); S=10**12
# If D < d(1-eps/sqrt(p*(1-p)))^2, witness violates eps.
# Downward rounded sqrt gives conservative necessary D.
def sqrt_lo(x):return F(isqrt(x.numerator*S*S//x.denominator),S)
rows=[]
# Finite exhaustive selection of sublevels L, d=L positive levels.
for L in range(2,10001):
 p=E/L; s=sqrt_lo(p*(1-p));lb=F(L)*(1-eps/s)**2 if s>eps else F(0)
 rows.append((lb,L,p))
lb,L,p=max(rows); D=-(-lb.numerator//lb.denominator);assert D>=600
# Achievable upper bound via exact spectral projection/reset with uniform sqrt(p)+p/2.
# Use square inequality to compare without floating point; 0<=epsilon-p/2.
def valid(L):
 p=E/(L+1);return eps>=p/2 and p<=(eps-p/2)**2
lo,hi=0,20000
while lo<hi:
 m=(lo+hi)//2
 if valid(m):hi=m
 else:lo=m+1
assert valid(lo) and (lo==0 or not valid(lo-1));U=lo+1
out={'reference_energy':'G=diag(0,1,2,...)','E':str(E),'epsilon':str(eps),'sublevels_checked':len(rows),'selected_L':L,'tail_probability':str(p),'dimension_lower_rational':str(lb),'memory_dimension_lower':D,'qubits_lower':(D-1).bit_length(),'projection_dimension_upper':U,'qubits_upper':(U-1).bit_length(),'scope':'arbitrary CPTP encoder/decoder through D-dimensional quantum memory, no bypass, reference-assisted; upper uses ideal spectral encoding; not unrestricted gate optimum'}
(P/'r07_memory.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
