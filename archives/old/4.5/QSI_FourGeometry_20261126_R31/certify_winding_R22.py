#!/usr/bin/env python3
"""QSI-22 exact finite combinatorial certificate for topological transition order.

No diagonalization and no approximation are involved.  The infinite-lift
shortest-loop statement is proved analytically in the paper; this executable
certificate independently checks short values L=2,..,6 and exhibits a
minimal-length ice-to-ice L-swap path in each direction.
"""
import argparse
from collections import deque
import json
from pathlib import Path
from qsi_core import Diamond, OFF

def shortest_noncontractible(L):
    # Lifted diamond vertices (sublattice, unrestricted integer FCC cell).
    start=(0,(0,0,0))
    seen={start:0};queue=deque([start])
    while queue:
        side,r=queue.popleft(); d=seen[(side,r)]
        if side==0 and d>0 and any(k!=0 for k in r) and all(k%L==0 for k in r):
            return d,r,len(seen)
        if d>=2*L:continue
        for o in OFF:
            q=(1,tuple(r[j]-o[j] for j in range(3))) if side==0 else (0,tuple(r[j]+o[j] for j in range(3)))
            if q not in seen:
                seen[q]=d+1;queue.append(q)
    raise AssertionError('no winding loop found')

def explicit_ice_winding(L,j):
    # j=0,1,2 is the primitive direction. Nonzero wind loop uses 0 and j+1 edge types.
    d=Diamond(L); k=1 if j!=0 else 2
    s=d.uniform_ice(plus=(0,k))
    cut_initial=d.flux(s)
    pair_ids=[]
    edge_by_cell_type={(tuple(cell),axis):idx for idx,(_,_,cell,axis,_) in enumerate(d.edges)}
    for m in range(L):
        c=[0,0,0]; c[j]=m
        c_next=c.copy();c_next[j]=(m+1)%L
        e0=edge_by_cell_type[(tuple(c),0)]
        ej=edge_by_cell_type[(tuple(c_next),j+1)]
        assert d.edges[e0][1]==d.edges[ej][1], 'same B tetra'
        assert ((s>>e0)&1)!=((s>>ej)&1)
        pair_ids.append((e0,ej))
    assert len(set(e for pair in pair_ids for e in pair))==2*L
    t=s
    for e,f in pair_ids:
        assert ((t>>e)&1)!=((t>>f)&1)
        t^=(1<<e)|(1<<f)
    assert d.is_ice(t)
    diff=tuple(b-a for a,b in zip(cut_initial,d.flux(t)))
    assert diff[j]!=0 and all(diff[x]==0 for x in range(3) if x!=j),diff
    return {'L':L,'direction':j+1,'swaps':L,'changed_spins':(s^t).bit_count(),'flux_change_2Phi':diff,'initial_ice':True,'final_ice':True,'pairs':pair_ids}

def main():
    rows=[]
    for L in range(2,7):
        n,w,states=shortest_noncontractible(L)
        assert n==2*L,(L,n,w)
        for j in range(3):
            rows.append(explicit_ice_winding(L,j))
        print('PASS L=',L,'shortest NC length=',n,'BFS lifted vertices=',states,'exact L-swap witnesses=3')
    output={'version':'QSI-22','status':'PASS',
      'geometry':'A_r--B_{r-o_a}, o_0=0, o_j=e_j, cubic cell Z_L^3',
      'selection_rule':'P_fluxprime D0 V D1 ... V Dn P_flux = 0 for distinct ice winding flux, n<L, all Di diagonal in spin-z',
      'minimum_nontrivial_winding_cycle_length':'2L, analytic lower bound with explicit equality witness',
      'optimal_exchange_order':'L, analytic sharpness for uniform real nonzero exchange',
      'tests':rows}
    root=Path(__file__).resolve().parent
    (root/'data'/'winding_R22_certificate.json').write_text(json.dumps(output,indent=2)+'\n')
    print('PASS total exact witnesses:',len(rows))
if __name__=='__main__': main()
