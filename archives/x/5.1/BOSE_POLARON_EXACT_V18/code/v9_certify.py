"""Exact-rational V9 trimer ground-state-transform and Hartree-gap constants.
Only standard-library arithmetic; the interval endpoints are not rounded floats.
"""
from fractions import Fraction as F
from pathlib import Path
import json
root = Path(__file__).resolve().parents[1]
# Product of softened inverse-power radial factors: phi=(s+b^2)^(-p/2).
p,b,lam=F(89,50),F(49,25),F('1.34027255')
b2=b*b; c=p-F(3,2)*p*p
assert c<0
bound=F(-29,400) # lower bound per radial factor; twice = -0.145

def expneg_upper(x):
    term=s=F(1)
    for j in range(1,25):
        term*=x/j; s+=term
    return 1/s
worst=F(100)
for i in range(12800):
    a,z=F(i,200),F(i+1,200)
    n=3*p*b2+c*z
    den=(z+b2)**2 if n>=0 else (a+b2)**2
    lower=n/den-lam*expneg_upper(a/2)
    assert lower>=bound, (i,lower)
    worst=min(worst,lower)
tail=c/64-lam*expneg_upper(F(32))
assert tail>=bound
# Hartree gap reference: rho=1/(32*16^3), sigma=m=M=1, U=W_2, g=50.
# Fourier inverse L1 bound C=216 follows from A<=2, B<=14, pi>3.
rho=F(1,131072);g=F(50);C=F(216);d=rho/C;delta=d/2
Q=16*(rho+rho*rho); A=Q/delta**2+2*g*rho
eta_trial=min(F(1,2),g*d/(2*A));eta=F(2,9)*g*d*eta_trial
assert eta>F(8,10**25)
assert g*rho-eta>0
out={'trimer':{'p':str(p),'b':str(b),'bins':12800,'bin_width':'1/200','lower_bound':str(2*bound),'worst_bin_lower_approx':float(worst),'tail_lower_approx':float(tail),'upper_bound_inherited_v6':'-165/1000000'},'hartree_gap':{'rho':str(rho),'g':str(g),'C':str(C),'d':str(d),'Q_upper':str(Q),'epsilon':str(eta_trial),'eta_exact':str(eta),'eta_approx':float(eta),'Hartree_energy_exact':str(g*rho),'strict_upper_exact':str(g*rho-eta)}}
(root/'verification/v9/certificate.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
