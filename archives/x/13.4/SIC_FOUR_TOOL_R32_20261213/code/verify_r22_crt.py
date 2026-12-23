#!/usr/bin/env python3
"""Exact finite CRT regression and constructive fourth-moment upper bounds.
Universal identities are proved analytically in Main R22.
"""
from fractions import Fraction as F
from collections import Counter
from math import gcd,isqrt
from pathlib import Path
import json

def cubic_moment(d):
    g=gcd(d,2)
    return F(sum(sum(v*v for v in Counter(6*j*(j-e)%d for j in range(d)).values()) for e in range(g)),g*d)

def split(d):
    for a in range(2,isqrt(d)+1):
        if d%a==0 and gcd(a,d//a)==1:yield a,d//a

exact_dims={2,3,4,5,6,7,8,12}
N=256
M={d:cubic_moment(d) for d in range(2,N+1)}
B={}; desc={};checks=0;strict=[]
for d in range(2,N+1):
    B[d]=M[d];desc[d]=['cubic',d]
    if d in exact_dims:
        B[d]=F(2*d,d+1);desc[d]=['exact_sic',d]
    for a,b in split(d):
        assert M[d]==M[a]*M[b],(d,a,b)
        checks+=1
        if B[a]*B[b]<B[d]:
            B[d]=B[a]*B[b];desc[d]=['CRT',a,b]
    assert F(2*d,d+1)<=B[d]<=M[d]
    if B[d]<M[d]:strict.append(d)
records={str(d):{'cubic_variance':str(M[d]-F(2*d,d+1)),'constructive_variance_bound':str(B[d]-F(2*d,d+1)),'construction':desc[d]} for d in range(2,N+1)}
Path('certificates/r22_crt_exact.json').write_text(json.dumps({'max_dimension':N,'crt_multiplicativity_checks':checks,'strict_improvements':strict,'records':records},indent=2)+'\n')
print('PASS:',checks,'exact CRT factorization checks;',len(strict),'strictly improved dimensions in [2,256] (includes exact re-certifications)')
for d in (10,14,15,21,30,35,42,70,105,210):print(d,records[str(d)])
