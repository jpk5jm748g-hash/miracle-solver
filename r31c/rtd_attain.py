#!/usr/bin/env python3
"""R31c: exact strict-inequality certificates for the 38 R7 weighted-traversal instances of book
Sec. 14.2.39 (Thm 18, Table 14.2.22 'attainability remains OPEN').  For each archived R7 certificate
(rectangle, profiles H, dual weights), we certify with the archived exact integer-tensor verifier
(RTD_R12/code/r7_cross.py verify, copied unchanged) that the SAME dual with eta replaced by
eta - delta, delta>0, is still nonnegative on the whole (u,Vs,Gr) rectangle.  Hence the crossing-case
supremum on that instance is <= eta - delta < eta: the R7 instance bound is not attained.
Usage: rtd_attain.py shard nshards"""
import sys, os, json
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'rtd_r7','code'))
from r7_cross import *
k,nk=map(int,sys.argv[1:3])
x=json.load(open(os.path.join(HERE,'rtd_r7','data','r7_cross.json'))); prior=json.load(open(os.path.join(HERE,'rtd_r7','data','r6_crossing.json')))['rows']
rows=[(i,r,p) for i,(r,p) in enumerate(zip(x['rows'],prior)) if r['method']=='R7 weighted']
print('R7 weighted instances',len(rows),flush=True); assert len(rows)==38
newtop={}
for n,(i,r,p) in enumerate(rows):
    if n%nk!=k: continue
    weights=list(map(Q,r['weights_exact'])); eta=weights[0]; prof=[list(map(Q,h)) for h in r['profiles']]
    v0,v1=map(Q,r['Vs']); g0,g1=map(Q,r['Gr_mS']); tt=list(tensors(v0,v1,g0,g1,prof))
    m=verify(weights,tt); assert m==Q(r['minimum_exact']) and m>=0
    c={a['case']:Q(a['eta_exact']) for a in p['cases']}; other=max(c['min_ge_a'],c['max_le_b'])
    got=None
    for dl in ['1e-4','3e-5','1e-5','3e-6','1e-6','3e-7','1e-7','3e-8','1e-8','1e-9','1e-10']:
        d=Q(dl)
        if d>=eta: continue
        mm=verify([eta-d,*weights[1:]],tt)
        if mm>=0: got=(d,mm); break
    tag=f"instance {n+1}/38 (leaf {i}, Vs={r['Vs']}, Gr={r['Gr_mS']} mS)"
    if got:
        d,mm=got; top=Q(r['upper_exact']); newtop[i]=max(eta-d,other)
        print(f"CERTIFIED: RTD 14.2 R7 {tag}: crossing-case dual stays >=0 (min {float(mm):.3e}) with eta lowered by {d}: sup eta_cross <= {float(eta-d):.9f} < R7 bound {float(eta):.9f}; R7 bound NOT attained on this instance (instance top {float(top):.7f} {'is the cross case' if top==eta else 'is set by a non-cross R6 case'}; non-cross cases <= {float(other):.7f})",flush=True)
    else:
        print(f"FAILED: RTD 14.2 R7 {tag}: no strict decrease delta>=1e-10 certified (min slack {m})",flush=True)
if nk==1:
    allt=[(newtop.get(i,Q(r['upper_exact'])),i,r['method']) for i,r in enumerate(x['rows'])]
    u=max(allt); old=Q(x['upper_exact'])
    print(f"SUMMARY: R7 uniform bound {float(old):.10f}; after strict decreases max over 124 leaves = {float(u[0]):.10f} (leaf {u[1]}, {u[2]}); strict = {u[0]<old}",flush=True)
