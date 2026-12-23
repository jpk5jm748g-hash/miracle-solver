"""Logical-to-grid blueprint, explicit routing and schedule counts.
No calibration, timing in seconds, or physical hardware data.
"""
import json,random
from pathlib import Path
from collections import Counter,deque
from fractions import Fraction as F
import r04_full_walk as w
import r05_walk as q
P=Path(__file__).parent
N=10
EDGES=[(a,b) for a in range(N) for b in range(a+1,N) if abs(a%5-b%5)+abs(a//5-b//5)==1]
ADJ={a:sorted(b if a==c else c for c,b in EDGES if a in (c,b)) for a in range(N)}
DIST=[[abs(a%5-b%5)+abs(a//5-b//5) for b in range(N)] for a in range(N)]
def placement(seq):
    pairs=Counter(tuple(sorted(g[1:])) for g in seq if g[0]=='cx')
    def cost(p):return sum(v*DIST[p[a]][p[b]] for (a,b),v in pairs.items())
    rng=random.Random(20261203);best=list(range(N));bestc=cost(best)
    for rep in range(100):
        p=list(range(N));rng.shuffle(p)
        while True:
            c=cost(p);win=None
            for a in range(N):
                for b in range(a+1,N):
                    t=p.copy();t[a],t[b]=t[b],t[a];v=cost(t)
                    if v<c:c=v;win=t
            if win is None:break
            p=win
        if c<bestc:bestc=c;best=p
    return best,bestc

def route(seq,initial,look=30):
    pos=initial.copy(); inv=[pos.index(i) for i in range(N)];out=[];swaps=0
    def swap(a,b):
        nonlocal swaps
        assert b in ADJ[a];out.extend([('cx',a,b),('cx',b,a),('cx',a,b)]);la,lb=inv[a],inv[b];inv[a],inv[b]=lb,la;pos[la],pos[lb]=b,a;swaps+=1
    for j,g in enumerate(seq):
        if g[0]!='cx':out.append((g[0],pos[g[1]],*g[2:]));continue
        a,b=g[1:];fut=[]
        for gg in seq[j+1:]:
            if gg[0]=='cx':fut.append(gg[1:]);
            if len(fut)>=look:break
        while DIST[pos[a]][pos[b]]>1:
            cand=[]
            for l,k in ((a,b),(b,a)):
                x,y=pos[l],pos[k]
                for z in ADJ[x]:
                    if DIST[z][y]!=DIST[x][y]-1:continue
                    pp=pos.copy();other=inv[z];pp[l],pp[other]=z,x
                    score=sum((look-i)*DIST[pp[c]][pp[d]] for i,(c,d) in enumerate(fut))
                    cand.append((score,x,z))
            _,x,z=min(cand);swap(x,z)
        out.append(('cx',pos[a],pos[b]))
    # Restore initial placement along a snake Hamiltonian path; adjacent swaps only.
    path=[0,1,2,3,4,9,8,7,6,5]
    target=[initial.index(x) for x in path]
    for j,l in enumerate(target):
        k=path.index(pos[l]);assert k>=j
        while k>j:swap(path[k-1],path[k]);k-=1
    assert pos==initial
    assert all(g[2] in ADJ[g[1]] for g in out if g[0]=='cx')
    return out,swaps

def simplify(seq):
    # Cancel inverse gates separated only by gates on disjoint wires. This is
    # exact even for superposition and ancillary controls.
    histories=[[] for _ in range(N)]; live=[]
    def wires(g):return g[1:3] if g[0]=='cx' else g[1:2]
    def inverse(g):
        if g[0] in ('ry','rz'):return (g[0],g[1],-g[2])
        if g[0]=='t':return ('tdg',g[1])
        if g[0]=='tdg':return ('t',g[1])
        return g
    for g in seq:
        ww=wires(g);last=histories[ww[0]][-1] if histories[ww[0]] else -1
        if last>=0 and all(histories[q] and histories[q][-1]==last for q in ww) and live[last]==inverse(g):
            live[last]=None
            for q0 in ww:histories[q0].pop()
        else:
            idx=len(live);live.append(g)
            for q0 in ww:histories[q0].append(idx)
    return [g for g in live if g is not None]

def depth(seq):
    avail=[0]*N
    for g in seq:
        touched=g[1:3] if g[0]=='cx' else g[1:2]
        t=max(avail[x] for x in touched)+1
        for x in touched:avail[x]=t
    return max(avail)

def main():
    w.select=q.select;w.reflect=q.reflect
    row=json.loads((P/'gqsp_results.json').read_text())['rows'][-1];base,_=w.circuit(row);seq,extra,_=q.dyadic(w.gates.copy(),24);err=base+extra
    raw_logical=len(seq);seq=simplify(seq)
    ini,cost=placement(seq)
    # Compare a small deterministic routing family; no optimum asserted.
    routes=[]
    for look in (8,15,30,50,80):
        candidate,swaps=route(seq,ini,look);routes.append((len(simplify(candidate)),look,candidate,swaps))
    _,look,raw,ns=min(routes,key=lambda x:(x[0],x[1]));out=simplify(raw)
    # Check exact mapping of computational basis on the initial physical placement by
    # comparing output isometry on the permuted logical register (numeric check).
    # Since initial labels can be chosen by state preparation, relabel the complete
    # physical sequence to logical labels for the numerical check, not for export.
    inv=[ini.index(x) for x in range(N)]
    check=[]
    import math
    for g in out:
        if g[0]=='cx':check.append((g[0],inv[g[1]],inv[g[2]]))
        elif g[0] in ('ry','rz'):check.append((g[0],inv[g[1]],float(g[2])*math.pi))
        else:check.append((g[0],inv[g[1]]))
    e,orth=q.simulate(check);assert e<float(err)+1e-10 and orth<1e-9
    assert len(raw)==len(seq)+3*ns and len(out)<=len(raw)
    q.qasm(out,'gqsp_grid_r05.qasm',True)
    allowed=(F(1,100)-err)/len(out)
    data={'grid_edges':EDGES,'logical_to_physical':ini,'logical_labels':['data0','data1','data2','data3','addr0','addr1','type','signal','flag','work'],'routing_swaps':ns,'selected_lookahead':look,'pre_cancellation_routed_gates':len(raw),'routed_gates':len(out),'gate_counts':dict(Counter(g[0] for g in out)),'unit_gate_depth':depth(out),'unrouted_depth':depth(seq),'logical_gates':len(seq),'raw_logical_gates':raw_logical,'candidate_counts':[[x[1],x[0]] for x in routes],'numeric_error':e,'numeric_isometry_defect':orth,'uniform_per_gate_error_budget':float(allowed),'scope':'2x5 nearest-neighbor conceptual architecture with initial logical placement and final restoration, ideal routing; no pulse calibration; depth counts unit layers only; placement heuristic, not global optimality'}
    (P/'r05_route.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
if __name__=='__main__':main()
