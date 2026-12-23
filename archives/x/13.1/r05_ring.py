"""R05: exact parity-network BFS and rational accepted lower-action ring.
BFS scope: CNOT-only basis changes, individual required Rz parities, restore identity.
"""
from collections import deque
from fractions import Fraction as F
from pathlib import Path
import json
from r04_nonuniform import certify
P=Path(__file__).parent

def parity_bfs(edges):
    start=(1,2,4,8); ts=(3,6,12,9); bit={t:1<<i for i,t in enumerate(ts)}
    root=(start,0); q=deque([root]); parents={root:None}; depth={root:0}
    while q:
        v=q.popleft(); rows,m=v
        if rows==start and m==15:
            moves=[]; steps=depth[v]; seen=len(parents)
            while parents[v] is not None:
                v0,c,t=parents[v]; moves.append((c,t)); v=v0
            return {'minimum_cx':steps,'discovered_states_at_acceptance':seen,'moves':moves[::-1]}
        for c,t in edges:
            rr=list(rows); rr[t]^=rr[c]; new=(tuple(rr),m|bit.get(rr[t],0))
            if new not in parents:
                parents[new]=(v,c,t); depth[new]=depth[v]+1; q.append(new)
    raise ValueError('unreachable')

def main():
    all_edges=[(c,t) for c in range(4) for t in range(4) if c!=t]
    networks={'all_to_all':parity_bfs(all_edges),'ring':parity_bfs([(c,t) for c,t in all_edges if (c-t)%4 in (1,3)])}
    assert all(x['minimum_cx']==8 for x in networks.values())
    # Rounded proposal. Shift B angles by integral half-periods in the floating
    # proposal only; acceptance does not rely on any periodic approximation.
    a=[F(526972,10**6),F(-53943,10**6),F(526971,10**6)]
    b=[F(182613,10**6),F(1439388,10**6),F(-804614,10**6),F(182613,10**6)]
    assert sum(a)==sum(b)==1
    row=certify(a,b,'r05')
    row['absolute_action']=str(F(row['absolute_a_action'])+F(row['absolute_b_action']))
    assert F(row['total_error_upper'])<F(867050209,10**11)
    assert F(row['absolute_action'])<F(492459,100000)
    out={'parity_bfs':networks,'ring':row}
    (P/'r05_ring.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
if __name__=='__main__': main()
