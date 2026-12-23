"""Check the displayed decimal enclosures directly against exact output fractions."""
import json
from fractions import Fraction as F
from pathlib import Path
root=Path(__file__).resolve().parents[1]/'verification/v18'
j=json.loads((root/'TRIMER_UPPER.json').read_text())
assert F('-0.000178137449387') <= F(j['rayleigh_lower_exact']) <= F(j['rayleigh_upper_exact']) <= F('-0.000178137449385')
j=json.loads((root/'CONTINUUM_MASS_CERT.json').read_text())
for row,(lo,hi) in zip(j['records'],[('0.98517318','0.98558643'),('0.98586866','0.98626222'),('0.98650179','0.98687748'),('0.99006316','0.99033889')]):
    assert F(lo) <= 1-2*F(row['I_upper_exact']) <= 1-2*F(row['I_lower_exact']) <= F(hi)
a=j['records'][0]
assert F('1.0146243')<=1/(1-2*F(a['I_lower_exact']))<=1/(1-2*F(a['I_upper_exact']))<=F('1.0150500')
print('PASS: all quoted endpoints checked against exact fractions')
