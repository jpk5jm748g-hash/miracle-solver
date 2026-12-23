"""Hierarchical ideal 128-port Benes tile, exact selection code and connectivity.
The netlist is logical, not GDS or a foundry PDK/LVS claim.
"""
import json, math, random
from pathlib import Path
P=Path(__file__).resolve().parent
from math import comb
switches={};wires=[]
def switch(path,stage):
    name='/'.join(map(str,path));assert name not in switches
    switches[name]={'stage':stage,'inputs':[name+':in0',name+':in1'],'outputs':[name+':out0',name+':out1']}
    return switches[name]['inputs'],switches[name]['outputs']
def network(n,path=(),stage=0):
    if n==2:return switch(path+('mid',),stage)
    front=[switch(path+('in',j),stage) for j in range(n//2)]
    sub=[network(n//2,path+(c,),stage+1) for c in [0,1]]
    laststage=stage+2*int(math.log2(n))-2
    back=[switch(path+('out',j),laststage) for j in range(n//2)]
    for j in range(n//2):
        for c in [0,1]:
            wires.append([front[j][1][c],sub[c][0][j]])
            wires.append([sub[c][1][j],back[j][0][c]])
    return [z for p in front for z in p[0]],[z for p in back for z in p[1]]
ins,outs=network(128)
assert len(switches)==832 and len(wires)==1536
assert len(set(a for a,b in wires))==len(wires)==len(set(b for a,b in wires))
lookup={p:s for s,v in switches.items() for p in v['inputs']+v['outputs']}
assert all(switches[lookup[a]]['stage']+1==switches[lookup[b]]['stage'] for a,b in wires)
assert len(set(ins+[b for a,b in wires]))==2*len(switches)
assert len(set(outs+[a for a,b in wires]))==2*len(switches)
# 100 selected of 108. A combinatorial number system encodes the eight unselected indices.
def rank_subset(seq):return sum(comb(a,j) for j,a in enumerate(seq,1))
def unrank_subset(rank,n,k):
    assert 0<=rank<comb(n,k);s=[];u=n-1
    for j in range(k,0,-1):
        while comb(u,j)>rank:u-=1
        s.append(u);rank-=comb(u,j);u-=1
    assert rank==0
    return sorted(s)
C=comb(108,8);bits=(C-1).bit_length()
rng=random.Random(8122026)
for _ in range(1000):
    s=sorted(rng.sample(range(108),8));z=rank_subset(s)
    assert 0<=z<C and unrank_subset(z,108,8)==s
(P/'tile_netlist_r08.json').write_text(json.dumps(dict(scope='ideal switch-level logical netlist; no dimensions, waveguide crossing, timing, DRC or physical LVS claimed',tile_count=100,candidate_inputs=108,unused_inputs=20,selected_outputs=100,unused_outputs=28,stages=13,switch_count_per_tile=len(switches),internal_wires_per_tile=len(wires),switches=switches,wires=wires,inputs=ins,outputs=outs,subset_code=dict(possible_subsets=C,bits_per_tile=bits,aggregate_joint_bits=(C**100-1).bit_length(),rank_unrank_tests=1000)),indent=2)+'\n')
print('Logical connectivity verified:',len(switches),'switches;',len(wires),'internal wires;',bits,'bits per tile')
