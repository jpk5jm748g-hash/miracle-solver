import json, math, numpy as np
from itertools import product
from collections import Counter
def s(p): return -p*math.log(p)-(1-p)*math.log1p(-p)
def gibbs(e,b):
    z=-b*e; m=z.max(); w=np.exp(z-m); p=w/w.sum()
    u=float(p@e); v=float(p@((e-u)**2)); ent=float(-p@np.log(p))
    return u,v,ent
# Quantum transverse-field model on 2x2x2 torus; unique unordered bonds.
sites=list(product(range(2),repeat=3)); ix={x:i for i,x in enumerate(sites)}
bonds=sorted({tuple(sorted((i,ix[tuple((x[k]+(k==a))%2 for k in range(3))]))) for i,x in enumerate(sites) for a in range(3)})
d=2**len(sites); H=np.zeros((d,d))
for z in range(d):
    H[z,z]=.7*sum(1-2*((z>>i)&1) for i in range(8))
    for i,j in bonds: H[z^(1<<i)^(1<<j),z]+=.3
e=np.linalg.eigvalsh(H); em=float(e.mean()); err=float(np.max(np.abs(e+e[::-1])))
rows=[]
for b in [-2.,-1.,0.,1.,2.]:
    u,v,ent=gibbs(e,b); rows.append([b,u,v,ent,b*b*v])
    if b<0: assert u>em
    if b>0: assert u<em
    assert v>0
assert err<1e-11
# Independent spins: exact shell counts, Gibbs volume monotonic.
n=20; shell=[math.comb(n,k) for k in range(n+1)]; vol=np.cumsum(shell)
assert sum(shell)==2**n and all(shell[k+1]<shell[k] for k in range(10,20)) and np.all(np.diff(vol)>0)
# Exact resonant collision: A inverted, B positive, partial swap.
pA,pB=.8,.2; alpha=.37; q=alpha*(pA-pB)
pa,pb=pA-q,pB+q
ds=s(pa)+s(pb)-s(pA)-s(pB)
assert ds>=0 and abs(pa+pb-pA-pB)<1e-14
# Davies two-state bath: beta0=log4, Gamma=1.
b0=math.log(4); p0=.2; pi=.8; pf=.5
cross=math.log((pi-p0)/(.5-p0))
F=lambda p:p-s(p)/b0
w=F(pi)-F(pf); q0=(s(pf)-s(pi))/b0
full=F(pi)-F(p0)
assert abs(w-(pi-pf+q0))<1e-14 and abs(full-.6)<1e-14
# Reversible preparation by quench + gap ramp; numerical quadrature test.
ramp=[]
for N in [100,1000,10000]:
    gap=np.linspace(1.,-1.,N+1); pp=1/(1+np.exp(b0*gap))
    # work on system along ramp plus isolated final quench
    wp=float(np.sum((pp[:-1]+pp[1:])/2*np.diff(gap))+2*pi)
    ramp.append([N,wp,abs(wp-full)])
    assert abs(wp-full)<1e-12
print(json.dumps(dict(bonds=len(bonds),dimension=d,spectral_reflection_residual=err,trace_mean=em,energies=[float(e[0]),float(e[-1])],gibbs_rows=rows,shell_sum=sum(shell),collision=dict(q=q,entropy_gain=ds),lifetime_Gamma_t=cross,partial_discharge=dict(W=w,Qminus=pi-pf,Qplus=q0,apparent_ratio=w/(pi-pf),total_ratio=w/(pi-pf+q0)),full_exergy=full,prep_ramp=ramp),indent=2))
