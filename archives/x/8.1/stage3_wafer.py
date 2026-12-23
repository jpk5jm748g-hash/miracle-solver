import numpy as np, json, math
from fractions import Fraction as F
from math import comb
from collections import defaultdict
# Exact combinatorial probability; independent candidates per tile, arbitrary correlation between tiles.
def tile_failure(m,n=100):
    return F(sum(comb(m,k)*99**k for k in range(n)),100**m)
m=100
while 100*tile_failure(m)>F(1,100):m+=1
assert 100*tile_failure(m)<=F(1,100)<100*tile_failure(m-1)
# Constructive Beneš network routing. Routes contain switch ids, input pins, output pins.
def benes(perm,prefix=()):
    N=len(perm); assert sorted(perm)==list(range(N)) and N>=2 and N&(N-1)==0
    if N==2:return [[(prefix+('mid',),i,perm[i])] for i in range(2)]
    inv=np.argsort(perm); color=[None]*N
    for i in range(N):
        if color[i] is not None:continue
        color[i]=0; stack=[i]
        while stack:
            a=stack.pop()
            for b in [a^1,int(inv[perm[a]^1])]:
                if color[b] is None:color[b]=1-color[a];stack.append(b)
                else:assert color[b]==1-color[a]
    sub=[]
    for c in range(2):
        q=[None]*(N//2)
        for i,j in enumerate(perm):
            if color[i]==c:q[i//2]=j//2
        sub.append(benes(q,prefix+(c,)))
    routes=[]
    for i,j in enumerate(perm):
        c=color[i]; routes.append([(prefix+('in',i//2),i%2,c)]+sub[c][i//2]+[(prefix+('out',j//2),c,j%2)])
    return routes
rng=np.random.default_rng(20261129); switches=0
for _ in range(200):
    perm=rng.permutation(128).tolist(); routes=benes(perm)
    used=defaultdict(list)
    for route in routes:
        assert len(route)==13
        for switch,i,j in route:used[switch].append((i,j))
    assert len(used)==832 and all(sorted(i for i,j in v)==[0,1] and sorted(j for i,j in v)==[0,1] for v in used.values())
    switches=len(used)
# Selected source-site counts, switch resource, path loss. Hypothetical switch attenuation.
loss=0.1; depth=13; N=10000; link=10**(-depth*loss/10)
max_db=-10*math.log10(.99)/(depth*N)
print(json.dumps({'stage':'wafer_routing','minimal_candidates_per_tile_union_target':m,'total_candidates':100*m,'exact_union_lower':float(1-100*tile_failure(m)),'previous_union_lower':float(1-100*tile_failure(m-1)),'independent_tile_yield':float((1-tile_failure(m))**100),'permutation_trials':200,'ports_per_tile':128,'switches_per_tile':switches,'total_switches':100*switches,'path_depth':depth,'example_switch_loss_dB':loss,'per_photon_switch_survival':link,'log10_all_photon_switch_survival':-depth*loss*N/10,'max_switch_loss_dB_for_99percent_all':max_db},indent=2))
# One-dimensional substrate heat equation, insulating top and fixed-temperature sink bottom.
# Uniform area-distributed heat flux; this example is not an actual package.
N=10000; power_per_source=1e-3; thickness=.0005; conduct=100.; area=.0001
P=N*power_per_source; dT=P*thickness/(conduct*area)
print(json.dumps({'stage':'thermal_slab','power_W':P,'area_m2':area,'thickness_m':thickness,'conductivity_W_mK':conduct,'temperature_rise_K':dT,'scope':'uniform flux, isothermal bottom, no interfaces; hypothetical inputs'}))
