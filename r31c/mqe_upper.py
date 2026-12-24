#!/usr/bin/env python3
"""R31c upper MQE certificate (book Sec. 14.7.32 Thm 30 compact stationary subsolution, R08 weighted
quadrature (14.7.143), R11 refinement 14.7.58.3), same R01 scalar benchmark, finer reaction step h and
peak p.  Usage: mqe_upper.py p_K h_K   (p/h must be an integer)."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mqe_common import *
pK=Q(sys.argv[1]); h=Q(sys.argv[2]); p=pK/h; assert p.denominator==1; p=int(p)
t_start=time.time()
f=[]; H=[Q(0)]
for j in range(p):
    fj=I*field(B+j*h)[0]-3*(j+1)*h
    f.append(fj); H.append(H[-1]+h*fj)
pot_ok = H[-1]>0 and all(x<H[-1] for x in H[:-1]) and f[-1]>0
if not pot_ok:
    print(f"FAILED: strict potential condition fails for p={pK}, h={h}"); sys.exit(0)
S=M=Q(0)
for j in range(p):
    d0=H[-1]-H[j];d1=H[-1]-H[j+1]
    l0,l1=rootlo(d0),rootlo(d1)
    u0=l0+Q(1,10**10) if d0 else Q(0)
    u1=l1+Q(1,10**10) if d1 else Q(0)
    den=l0+l1;assert den>0
    dx=ceilgrid(h/5/den,10**12)
    mean=j*h+h*min(Q(1),(2*u0+u1)/(3*den))
    mean=ceilgrid(mean,10**10)
    S+=dx;M+=dx*mean
upper=C*M
assert S<2
print(f"CERTIFIED: QUENCH 14.7 scalar R01 benchmark upper MQE: Q_MQE <= {float(upper):.9f} J (exact {upper}); compact subsolution peak B0+{pK} K, h={h} K, {p} exact cells, support <= {float(S):.10f} m < 2 m; interior (reflected) witness <= {float(2*upper):.9f} J",flush=True)
print('elapsed_s',round(time.time()-t_start,1))
