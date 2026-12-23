"""Exact rational certifications for R3 efficiency and Gaussian tolerance."""
from fractions import Fraction
from math import factorial
import json
from pathlib import Path

L=9
kappa=Fraction(1)
delta=Fraction(1,5000)
# On [pi/6,5pi/6], 2 kappa sin(q) >= kappa = 1.
r_bound=(L*delta/(kappa-L*delta))**2
eta_lower=1-r_bound
assert eta_lower == Fraction(24910000,24910081)
assert eta_lower > Fraction(9999967,10000000)  # > 99.99967 percent

# Normal variables sd 1/25000; threshold 1/5000 = 5 sd.
# Union bound: 1-36 exp(-25/2). Taylor lower bound e^x >= S_45(x).
x=Fraction(25,2)
S=sum((x**k)/factorial(k) for k in range(46))
prob_lower=1-Fraction(36,1)/S
assert prob_lower > Fraction(99986,100000) # exact rational
out={
 'transport_reflection_fraction_bound':str(r_bound),
 'transport_eta_lower_fraction':str(eta_lower),
 'transport_eta_lower_decimal':float(eta_lower),
 'gaussian_event_lower_bound_formula':'1-36*exp(-25/2)',
 'gaussian_event_rational_lower_certification':'1-36/S_45(25/2)',
 'gaussian_event_rational_lower_decimal':float(prob_lower),
 'proved_gaussian_event_probability_greater_than':'0.99986',
 'certification':'integer / Fraction only, S_45 is a finite positive exponential Taylor sum'
}
root=Path(__file__).resolve().parents[1]
(root/'results'/'r3_rational_cert.json').write_text(json.dumps(out,indent=2),encoding='utf8')
print(json.dumps(out,indent=2))
