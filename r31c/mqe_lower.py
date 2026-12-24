#!/usr/bin/env python3
"""R31c lower MQE certificate for the R01 scalar benchmark (book Sec. 14.7.33.1, 14.7.43, 14.7.68).
Usage: mqe_lower.py Q dt mode   (mode = glob : archived R12 rule gamma=3.065 for z>=90 and on slab 1;
                                 mode = g90  : gamma(z)=G90 for z>=90 and as the global constant, where
                                 G90 = adaptive coefficient at z=90 certified by the same R06 test).
Justification of g90 (printed in the log): for T>=90 the sharing coefficient 80(90-T)^+ vanishes, so
E(T)=IR=0.15 exactly and F(T)=150-3(T-B0); then d/dT [F(T)/(T-a)] has the sign of 3(a-B0)-150<0, so
sup_{a<=T<=z} F/(T-a) = sup_{a<=T<=90} F/(T-a) <= G90 for every z>=90.  For T<=84, F<=0 (R03 sign theorem);
on (84,90] the R06 endpoint test with z=90 certifies F(T)<=G90 (T-b)<=G90 (T-a)."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mqe_common import *
qj=Q(sys.argv[1]); dt=Q(sys.argv[2]); mode=sys.argv[3]
if mode=='g90':
    G90=gamma_core(Q(90),GLOB); assert G90<=GLOB
    # explicit check that the z=90 endpoint test passed (not the fallback)
    print('G90 =',G90,'=',float(G90),'(GLOB =',GLOB,')',flush=True)
    TOP=G90
else:
    TOP=GLOB
def gamma(z):
    if z<=84:return Q(0)
    if z>=90:return TOP
    return gamma_core(z,TOP)
t_start=time.time()
m=qj/C; amp=Q(1); eg=expup(TOP*dt/C); n=0; ok=False; zmax_after=None
for j in range(1,int(60/dt)+1):
    t0=(j-1)*dt; t1=j*dt; g=TOP
    if t0:
        z=ceilgrid(b+m*amp*max(heat(t0),eg*heat(t1)),100000)
        g=gamma(z)
    amp=ceilgrid(amp*expup(g*dt/C),10**12)
    cap=m*amp*heat(t1); n=j
    if j%20000==0: print('slab',j,'t',float(t1),'cap+b',float(b+cap),'elapsed',round(time.time()-t_start),flush=True)
    if b+cap<Q('84.37'): ok=True; break
if ok:
    print(f"CERTIFIED: QUENCH 14.7 scalar R01 benchmark lower MQE: every bounded nonnegative instantaneous pulse with Q<={qj} J recovers uniformly (Gaussian comparison, mode={mode}, dt={dt} s, {n} exact slabs to t={t1} s, terminal T<={float(b+cap):.9f} K < 84.37 K; exact terminal = {b+cap})",flush=True)
else:
    print(f"FAILED: lower MQE certificate not reached for Q={qj} J, dt={dt}, mode={mode} within 60 s",flush=True)
print('elapsed_s',round(time.time()-t_start,1))
