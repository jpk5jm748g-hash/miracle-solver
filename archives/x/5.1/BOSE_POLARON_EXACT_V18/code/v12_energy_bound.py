"""Exact rational check of the fixed-range Gaussian insertion-gap example."""
from fractions import Fraction as F
from pathlib import Path
import json
# Machin formula, alternating series. n is the final summation index.
def at(x,n):return sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n+1)),F(0))
pi_lo=16*at(F(1,5),9)-4*at(F(1,239),4)
assert pi_lo>F('3.14159')
term=total=F(1)
for j in range(1,25):term*=F(18,j);total+=term
q=1/total
factor=(1+2*q/(1-q))**3
wmax=F('0.0635')
assert (factor/wmax)**2 < (2*pi_lo)**3
rho=F(1,2);u=F(3,4);g=F(12);c=min(F(1),g/u)
bound=c*u*(rho-wmax)/2
assert bound==F('0.1636875')
out={'assumptions':'L>=6, rho_L>=1/2, tau=sigma=1, m=M=1, u=3/4, g=12','periodic_W_at_zero_upper':str(wmax),'energy_shift_lower_exact':str(bound),'energy_shift_lower_decimal':float(bound),'pi_lower_exact':str(pi_lo),'exp_minus18_upper_exact':str(q)}
root=Path(__file__).resolve().parents[1];(root/'verification/v12/ENERGY_GAP.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
