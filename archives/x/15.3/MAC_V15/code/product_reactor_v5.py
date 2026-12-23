"""Exact rational uniformization of an illustrative 3-D toroidal cell graph.
All rate coefficients are constructed examples, NOT calibrated to the actual reaction.
State labels follow feed-equivalent material, not mass of each individual chemical.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
import json, math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
ROOT=Path(__file__).resolve().parents[1]
# angular periodic axis and cross-section disk cell centers; no-flux on outer disk
DISK=[(x,y) for x in range(-2,3) for y in range(-2,3) if x*x+y*y<=4]
CELLS=[(a,x,y) for a in range(12) for x,y in DISK]
IDX={v:i for i,v in enumerate(CELLS)}; M=len(CELLS)
# A=feed, S/T=pair spin populations, D=unrecovered desired pathway
# P=recovered, U=irreversible side pathway, L=unrecovered target lost
D=100; LAM=500; TIME=12; Z=F(LAM*TIME,D); K=180
N=4*M+3; P,U,L=range(4*M,N)

def matrix(b,a):
    rows=[defaultdict(int) for _ in range(N)]
    def add(i,j,q):
        if q: rows[i][j]+=q
    for c,(th,x,y) in enumerate(CELLS):
        def ix(s):return s*M+c
        # periodic one-way transport and reversible nearest-neighbor cell exchange
        for s in range(4):
            add(ix(s),s*M+IDX[((th+1)%12,x,y)],35)
            add(ix(s),s*M+IDX[((th-1)%12,x,y)],8)
            for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]:
                k=(th,x+dx,y+dy)
                if k in IDX:add(ix(s),s*M+IDX[k],9)
        # Dimensionless constructed spatially varying acoustic and spin rates.
        # Spin mixing and rates are not taken from Py-DMA.
        acoustic=a*(10+5*(th%3)+2*(x*x+y*y))
        add(ix(0),ix(2),70+acoustic) # triplet precursor generation
        add(ix(1),ix(2),24-12*b)
        add(ix(2),ix(1),30+30*b)
        add(ix(1),ix(3),65+acoustic)
        add(ix(1),ix(0),25) # geminate return is retry, not irreversible loss
        add(ix(2),U,15)
        add(ix(1),U,3)
        add(ix(3),P,90+10*a)
        add(ix(3),L,2)
    for i,r in enumerate(rows):
        assert sum(r.values())<=LAM
        r[i]+=LAM-sum(r.values())
        assert sum(r.values())==LAM and min(r.values())>=0
    return rows

def exp_pos_bounds(z,k):
    # sum through k, geometric upper bound to positive tail
    t=F(1); s=t
    for n in range(1,k+1):t*=z/n;s+=t
    first=t*z/(k+1); ratio=z/(k+2); assert ratio<1
    return s,s+first/(1-ratio)

def certify(b,a):
    rows=matrix(b,a); start=IDX[(0,0,0)]
    v=[0]*N; v[start]=1; scale=1
    w=F(1); sums=[F(0)]*4
    for n in range(K+1):
        counts=[v[P],v[U],v[L],sum(v[:4*M])]
        assert sum(counts)==scale
        for j,c in enumerate(counts): sums[j]+=w*F(c,scale)
        if n==K:break
        new=[0]*N
        for i,r in enumerate(rows):
            if v[i]:
                for j,q in r.items():new[j]+=q*v[i]
        v=new; scale*=LAM; w*=Z/(n+1)
    el,eh=exp_pos_bounds(Z,K); tail=1-el/eh
    intervals=[(s/eh,min(F(1),s/el+tail)) for s in sums]
    # independently compute using floating sparse matrix exponential (diagnostic)
    ii=[];jj=[];vv=[]
    for i,r in enumerate(rows):
        for j,q in r.items():ii.append(j);jj.append(i);vv.append(F(q-(LAM if i==j else 0),D))
    G=coo_matrix((np.array(vv,dtype=float),(ii,jj)),shape=(N,N)).tocsr()
    init=np.zeros(N);init[start]=1
    y=expm_multiply(G*TIME,init); vals=[y[P],y[U],y[L],y[:4*M].sum()]
    err=max(abs(float((lo+hi)/2)-v) for (lo,hi),v in zip(intervals,vals))
    # Produce outward-rounded decimals from exact fractions, not nearest float
    def out(q,upper):
        den=10**18; p=q.numerator*den; n,d=divmod(p,q.denominator); n+=int(upper and d!=0);return f'{n//den}.{n%den:018d}'
    return dict(magnetic=b,acoustic=a,intervals={k:[out(lo,False),out(hi,True)] for k,(lo,hi) in zip(['recovered','side','lost_target','remaining'],intervals)},poisson_tail_upper=out(tail,True),float_comparison_max_error=err,exact_width_max=float(max(hi-lo for lo,hi in intervals)))

def main():
    results=[certify(b,a) for b,a in [(0,0),(1,0),(0,1),(1,1)]]
    p=[list(map(F,r['intervals']['recovered'])) for r in results]; lo=p[3][0]-p[1][1]-p[2][1]+p[0][0];hi=p[3][1]-p[1][0]-p[2][0]+p[0][1]
    output=dict(scope='constructed rates; not measured pivalaldehyde kinetics or validated continuum geometry',cells=M,states=N,uniformization_mean=str(Z),terms=K+1,time=TIME,arms=results,interaction_interval=[str(lo),str(hi)],interaction_decimal=[float(lo),float(hi)])
    (ROOT/'results/product_reactor_v5.json').write_text(json.dumps(output,indent=2));print(json.dumps(output,indent=2))
if __name__=='__main__':main()
