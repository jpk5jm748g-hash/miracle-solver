#!/usr/bin/env python3
"""Exact V17 certificate: physical two-copy twirl, open-chain endpoint
merging, integer four-site transfer, and direct Born-record cross-check.
Finite checks supplement, not replace, the analytic all-size proof.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json, math
import numpy as np
from verify_extension_v16 import apply, mask_project, purity
ROOT=Path(__file__).resolve().parents[1]

def bit(s,i): return (s>>i)&1

def direct_pair(d,s,m):
    # Compute global two-copy Haar projection from traces, not from the
    # onsite-twirl + mismatch expansion used in the theorem.
    q=d*d; tr=trf=1
    for i in range(2):
        x,y=(d,d) if bit(m,i) else ((d,d*d) if bit(s,i) else (d*d,d))
        tr*=x; trf*=y
    z=d**m.bit_count()
    return (z*F(q*tr-trf,q*(q*q-1)), z*F(q*trf-tr,q*(q*q-1)))

def path_pair(d,s,m):
    out=[F(0),F(0)]
    for u in range(4):
        if ((s^u)&(3^m)): continue
        w=F(d,d+1)**m.bit_count()
        if u in (0,3): out[u//3]+=w
        else:
            for k in (0,1): out[k]+=w*F(d,d*d+1)
    return tuple(out)

def local_checks():
    n=0
    for d in range(2,9):
        for s,m in product(range(4),repeat=2):
            a=direct_pair(d,s,m); b=path_pair(d,s,m)
            assert a==b and min(a)>=0
            n+=1
    return n

def merged_masks(ms,N):
    # Full matching then partial matching; idle boundary measurements
    # commute backward through the partial layer and repeated measurements
    # on a site have only compatible nonzero records.
    edge=1|(1<<(N-1)); out=list(ms)
    for j in range(1,len(ms),2):
        out[j-1]|=out[j]&edge;out[j]&=~edge
    return out

def integer_layer(N,full,m):
    pairs=list(zip(range(0 if full else 1,N-1,2),range(1 if full else 2,N,2)))
    denom=15**len(pairs); mat=np.zeros((1<<N,1<<N),dtype=np.int64)
    for s in range(1<<N):
        histories={s:F(1)}
        for i,j in pairs:
            tmp={}; mask=(1<<i)|(1<<j); sb=bit(s,i)+2*bit(s,j); mb=bit(m,i)+2*bit(m,j)
            for v,w in histories.items():
                for a,c in enumerate(direct_pair(2,sb,mb)):
                    if c:
                        z=(v&~mask)|(mask if a else 0)
                        tmp[z]=tmp.get(z,F(0))+w*c
            histories=tmp
        for z,w in histories.items():
            v=w*denom;assert v.denominator==1
            mat[s,z]=int(v)
    return mat,denom

def min_update(N,ms):
    # Independent literal path enumeration with min-plus cost, including
    # measurement flips and the simultaneous independent pair updates.
    costs={((1<<(N//2))-1):0}
    for k in range(len(ms)-1,-1,-1):
        m=ms[k];pairs=list(zip(range(k%2,N-1,2),range(k%2+1,N,2)))
        nxt={}
        for s,c in costs.items():
            for u in range(1<<N):
                if (s^u)&~m:continue
                h={u:c}
                for i,j in pairs:
                    g={};pair=(1<<i)|(1<<j)
                    for v,z in h.items():
                        if bit(v,i)==bit(v,j):g[v]=min(g.get(v,999),z)
                        else:
                            for w in (v&~pair,v|pair):g[w]=min(g.get(w,999),z+1)
                    h=g
                for v,z in h.items():nxt[v]=min(nxt.get(v,999),z)
        costs=nxt
    return min(costs.values())

def four_site_all_masks():
    N=4; t=4;n=N//2;eta=F(4,5);b=F(4,3)
    tabs={(full,m):integer_layer(N,full,m) for full in (True,False) for m in range(16) if full or not(m&9)}
    # Independent direct Haar trace recursion; the product input maximizes
    # every nonnegative swap contraction. All 65536 original masks.
    den=15**6; bounds={m:b**m*eta**max(0,n-m) for m in range(N*t+1)}
    sums={}; count=0; min_checks=0
    cache={}
    for orig in product(range(16),repeat=4):
        ms=tuple(merged_masks(orig,N)); m=sum(x.bit_count() for x in orig); eff=sum(x.bit_count() for x in ms)
        if ms not in cache:
            v=np.ones(16,dtype=np.int64)
            for k in range(4): v=tabs[(k%2==0,ms[k])][0]@v
            cache[ms]=int(v[(1<<n)-1])
        val=F(cache[ms],den)
        assert val<=bounds[eff]<=bounds[m]
        if m<=n:
            assert min_update(N,ms)>=max(0,n-eff);min_checks+=1
        count+=1
        sums[m]=sums.get(m,F(0))+val
    return {'original_masks':count,'distinct_merged_masks':len(cache),'nontrivial_or_boundary_min_cost_checks':min_checks,'sum_scaled_collision_by_original_m':{str(k):str(v) for k,v in sorted(sums.items())}}

def n2_checks():
    # Compare the trace transfer to the independent Haar-state Dirichlet
    # moment formula (two layers, the second identity).
    c=0
    for d in range(2,9):
        for orig in product(range(4),repeat=2):
            m=merged_masks(orig,2)[0];k=m.bit_count()
            value=sum(direct_pair(d,1,m))
            expect=(F(2*d,d*d+1) if not k else F(d*d+d**k,d*d+1))
            assert value==expect;c+=1
    return c

def exact_physical_records():
    # Direct full-state rational quantum trajectories, with all zero Born
    # weights retained. The gates here are not Haar samples; this verifies
    # the physical Born-to-collision inequality independent of averaging.
    R=[[3,-4],[4,3]]; M=np.zeros((4,4),dtype=np.int64)
    for a,b in product(range(4),repeat=2): M[a^(2 if a&1 else 0),b]=R[a&1][b&1]*R[a>>1][b>>1]
    assert np.array_equal(M.T@M,625*np.eye(4,dtype=int))
    from collections import defaultdict
    masks=defaultdict(list);v=apply(apply([1]+[0]*15,M,(0,1)),M,(2,3));den=25**6
    for r1 in product((-1,0,1),repeat=4):
        y=apply(mask_project(v,r1),M,(1,2))
        for r2 in product((-1,0,1),repeat=4):
            w,t=purity(mask_project(y,r2));masks[tuple(z>=0 for z in r1+r2)].append((F(w,den),F(t,den*den)))
    for rows in masks.values():
        assert sum(w for w,t in rows)==1
        assert all(0<=t<=w*w for w,t in rows)
        P=sum(t/w for w,t in rows if w)
        assert P*P<=len(rows)*sum(t for w,t in rows)
    return {'masks':len(masks),'records':sum(map(len,masks.values()))}

if __name__=='__main__':
    result={'local_trace_vs_path':local_checks(),'two_qudit_dirichlet':n2_checks(),'four_site_transfer':four_site_all_masks(),'exact_physical_records':exact_physical_records()}
    (ROOT/'data'/'v17_exact_certificates.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2));print('V17 PASS')
