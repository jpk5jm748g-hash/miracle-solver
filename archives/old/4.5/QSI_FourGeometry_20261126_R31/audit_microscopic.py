#!/usr/bin/env python3
"""Independent L=4 microscopic three-swap path verification for a single ice state.
Number of spins is 256, but no 2^256 vector is allocated.
Uses an exact bipartite max flow to construct an ice state with flippable hexagons.
The local general counting argument is in the Supplement; this test is not a
computer proof over all L>=4 configurations.
"""
from collections import Counter
import pathlib,json,time
from qsi_core import Diamond,fixed_flippable_ice,audit_third_order_for_state
D=Diamond(4); s=fixed_flippable_ice(D,0)
assert D.is_ice(s)
data=audit_third_order_for_state(D,s)
assert data[0][1:3]==(1024,1024.0),data[0]
assert len(data)>1
for mask,count,weight,den in data[1:]:
 assert count==12 and weight==12 and den==Counter({(1,1):12})
output={'L':4,'Ns':len(D.edges),'Nt':len(D.tetra),'Nb':len(D.pair_masks),'contractible_hexagons':len(D.contractible_hexagons()),'checked_state_hex':hex(s),'check_is_exact_spin_ice':True,'number_flippable_hexagons_in_checked_state':len(data)-1,
 'second_order_diagonal_paths':len(D.active_swaps(s)),'third_order_scalar_paths':data[0][1], 'third_order_scalar_weight':data[0][2], 'third_order_scalar_denominators':{str(k):v for k,v in data[0][3].items()},'third_order_hex_paths_each':[x[1] for x in data[1:]],'third_order_hex_weights_each':[x[2] for x in data[1:]],'third_order_hex_denominators_each':[{str(k):v for k,v in x[3].items()} for x in data[1:]], 'claim_scope':'Exact combinatorial audit for this one 256-spin ice state only. Global L>=4 proof is local graph argument in Supplement.'}
p=pathlib.Path(__file__).resolve().parent/'data'/'microscopic_L4_path_audit.json'
p.write_text(json.dumps(output,indent=2))
print(json.dumps(output,indent=2))
