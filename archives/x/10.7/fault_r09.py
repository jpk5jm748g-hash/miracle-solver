#!/usr/bin/env python3
"""Reference full-frame vote. NOT an independent fault or WCET certificate."""
from itertools import product
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import os, json

def equal_files(a,b,nbytes):
    if a is None or b is None:return False
    try:
        with open(a,'rb') as f,open(b,'rb') as g:
            if os.fstat(f.fileno()).st_size!=nbytes or os.fstat(g.fileno()).st_size!=nbytes:return False
            eq=True
            for _ in range(0,nbytes,1<<20):
                x=f.read(1<<20);y=g.read(1<<20);eq=eq and x==y
            return eq
    except OSError:return False

def vote(paths,nbytes):
    """Private, immutable, isolated lane files required. All 3 comparisons run.
    Any equal pair of full-length frames wins. No majority -> abort.
    """
    if len(paths)!=3 or nbytes<=0:raise ValueError('vote inputs')
    checks=[equal_files(paths[i],paths[j],nbytes) for i,j in [(0,1),(0,2),(1,2)]]
    for yes,i in zip(checks,[0,0,1]):
        if yes:return paths[i]
    return None

def verify():
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        p=Path(td);good=p/'correct';bad=p/'bad';bad2=p/'bad2';short=p/'short'
        good.write_bytes(b'correct');bad.write_bytes(b'xxxxxxx');bad2.write_bytes(b'yyyyyyy');short.write_bytes(b'x')
        cases=0
        for triple in product([good,bad,bad2,short,None],repeat=3):
            z=vote(triple,7)
            if triple.count(good)>=2:assert z==good
            if z is not None:assert sum(x is not None and x.read_bytes()==z.read_bytes() for x in triple)>=2
            cases+=1
        # Explicit common-mode counterexample: vote cannot detect two agreeing wrong replicas.
        assert vote([good,bad,bad],7)==bad
    return cases
