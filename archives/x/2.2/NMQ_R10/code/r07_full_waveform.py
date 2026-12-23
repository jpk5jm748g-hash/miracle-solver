"""Exact rational and fixed-point certificates for R07 exchange model.
No optimization solver is required to verify the selected waveform or all-waveform upper bound.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
T=F(3); S=F(2); Emax=F(43,10); Q=2**40; M=128
# Six segments, selected by ordinary floating-point search; all claims below exact.
k=[F(0),F(5063,10000),F(15063,10000),F(2),F(15063,10000),F(5063,10000),F(0)]
h=F(1,2); dt=h/M; N=6*M
E=sum(h*(a*a+a*b+b*b)/3 for a,b in zip(k,k[1:]))
assert E<=Emax and all(0<=a<=2 for a in k) and max(abs(a-b)/h for a,b in zip(k,k[1:]))<=S

def fixed(x):return x.numerator*Q//x.denominator

def prop(delta):
    w,x,y,z=Q,0,0,0
    Z=fixed(delta*dt/2)
    for a,b in zip(k,k[1:]):
        for j in range(M):
            t=F(2*j+1,2*M); u=a+(b-a)*t
            X=fixed(u*dt/2)
            r=(X*X+Z*Z)//Q; r2=r*r//Q; r3=r2*r//Q
            C=Q-r//2+r2//24-r3//720
            B=Q-r//6+r2//120-r3//5040
            X=X*B//Q; ZZ=Z*B//Q
            w,x,y,z=((C*w-X*x-ZZ*z)//Q,(C*x+X*w-ZZ*y)//Q,(C*y+ZZ*x-X*z)//Q,(C*z+ZZ*w+X*y)//Q)
    return F((Q+x)**2+y*y,4*Q*Q)
# Per-step Taylor remainder at true radius < 1/128; conservative fixed-point bound inherited from R06.
assert (F(1,128)**8)/factorial(8)<F(1,Q)
assert F(34*N,Q)<F(1,2)
e_num=F(2*34*N,Q)
e_mid=F(3,5)*S*T*dt*dt/24
err=2*(e_num+e_mid)
f=[prop(d) for d in (F(0),F(3,5))]
lower=min(f)-err
# Area bound via the exact R06 minimum energy at c=73/50.
c=F(73,50); area=c*T-c*c/S; en=c*c*T-F(4,3)*c*c*c/S
assert en>Emax and area<F(10,3)
# Certified rational sin/cos lower bounds at 5/3, alternating remainder.
a=F(5,3)
sinlo=sum((-1)**j*a**(2*j+1)/factorial(2*j+1) for j in range(6))
coslo=sum((-1)**j*a**(2*j)/factorial(2*j) for j in range(6))
assert sinlo>F(99,100) and coslo>-F(1,10)
b=F(9,10)
sinhrem=sum(b**j/factorial(j) for j in (3,5,7,9))
next_term=b**11/factorial(11)
sinhhi=sinhrem+next_term/(1-b*b/(12*13))
assert sinhhi<F(127,1000)
zlo=F(3,10)*(F(99,100)-F(4,3)*F(1,10))-F(127,1000)
assert zlo==F(13,100)
upper=(2-zlo*zlo/2)**2/4
assert F(0)<lower<upper<1
out={'scope':'All nonnegative Lipschitz exchange waveforms with R06 endpoint, amplitude, slew and energy constraints; lower from one feasible six-segment waveform; upper from an analytic detuning obstruction, not a tight global optimum','knots':list(map(str,k)),'dimensionless_energy':str(E),'energy_pJ':str(E/25),'energy_pJ_decimal':float(E/25),'time_ns':60,'max_voltage_mV':float(max(k)*10),'max_slew_V_per_s':float(max(abs(a-b)/h for a,b in zip(k,k[1:]))*500000),'midpoint_count_per_scenario':N,'quaternion_scale':Q,'midpoint_error':str(e_mid),'rounding_error':str(e_num),'fidelity_error':str(err),'scenario_estimates':[float(x) for x in f],'lower_exact':str(lower),'upper_exact':str(upper),'lower':float(lower),'upper':float(upper),'gap':float(upper-lower),'area_bound_exact':str(area),'area_comparator_energy':str(en),'sin_lower':str(sinlo),'cos_lower':str(coslo),'sinh_remainder_upper':str(sinhhi),'z_lower_exact':str(zlo)}
(ROOT/'data/r07_full_waveform_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
