"""Exact integer geometry and finite spin-ice ring graph; Python 3.10+, NumPy/SciPy.
Uses an FCC primitive cell labeling; edge e=(r,a) joins A_r to B_{r-o_a}.
Bit 1 encodes S^z=+1/2 and bit 0 encodes S^z=-1/2.
"""
import itertools
import collections
import numpy as np

OFF=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
A1=np.array([0,.5,.5]); A2=np.array([.5,0,.5]); A3=np.array([.5,.5,0])
PRIM=np.array([A1,A2,A3])
DELTA=np.array([.25,.25,.25])

class Diamond:
 def __init__(self,L):
  assert L>=2; self.L=L; self.coords=list(itertools.product(range(L),repeat=3)); self.Nc=len(self.coords)
  self.Ai={c:i for i,c in enumerate(self.coords)};self.Bi={c:self.Nc+i for i,c in enumerate(self.coords)}
  self.edges=[];self.adj=[[] for _ in range(2*self.Nc)];self.Ablocks=[];self.Bblocks=[[] for _ in self.coords]
  self.rxyz=[];self.axes=[]
  for c in self.coords:
   edge_idxs=[]
   for a,o in enumerate(OFF):
    b=tuple((c[j]-o[j])%L for j in range(3));u=self.Ai[c];v=self.Bi[b];ei=len(self.edges)
    self.edges.append((u,v,c,a,b));edge_idxs.append(ei);self.Bblocks[self.Bi[b]-self.Nc].append(ei)
    self.adj[u].append((v,ei));self.adj[v].append((u,ei))
    ra=np.dot(np.array(c,dtype=float),PRIM)
    dv=DELTA-(PRIM[a-1] if a else 0)
    self.rxyz.append(ra+.5*dv);self.axes.append(dv/np.linalg.norm(dv))
   self.Ablocks.append(tuple(edge_idxs))
  self.rxyz=np.array(self.rxyz);self.axes=np.array(self.axes)
  self.tetra=self.Ablocks+self.Bblocks
  self.pair_masks=[]
  for block in self.tetra:
   for i,j in itertools.combinations(block,2):self.pair_masks.append((1<<i)|(1<<j))
  assert len(self.pair_masks)==12*self.Nc
  self.pair_set=set(self.pair_masks)
  self.hexagons=None
 def charge_energy_units(self,state):
  # H0/Jzz = 0.5*sum_t Q_t^2, with Q_t = up_count - 2.
  return sum(((sum((state>>e)&1 for e in tet)-2)**2) for tet in self.tetra)//2
 def is_ice(self,state):
  return all(sum((state>>e)&1 for e in t)==2 for t in self.tetra)
 def uniform_ice(self,plus=(0,1)):
  s=sum(1<<ei for ei,e in enumerate(self.edges) if e[3] in plus)
  assert self.is_ice(s)
  return s
 def active_swaps(self,s):
  return [pm for pm in self.pair_masks if (s&pm).bit_count()==1]
 def cycles(self,n):
  cs=set()
  for st in range(2*self.Nc):
   def rec(v,seen,path):
    if len(path)==n:
     if v==st:cs.add(tuple(sorted(path)))
     return
    if v==st and path:return
    for nxt,e in self.adj[v]:
     if e in path:continue
     if nxt not in seen or (nxt==st and len(path)+1==n):rec(nxt,seen|{nxt},path+[e])
   rec(st,{st},[])
  return sorted(cs)
 def ordered_cycle(self,cyc):
  used={cyc[0]};e0=cyc[0];u,v,*_=self.edges[e0];cur=v;seq=[e0];sig=[1]
  while cur!=u:
   (nxt,e), = [(q,e) for q,e in self.adj[cur] if e in cyc and e not in used]
   sig.append(1 if self.edges[e][0]==cur else -1)
   seq.append(e);used.add(e);cur=nxt
  assert len(seq)==len(cyc)
  return tuple(seq),tuple(sig)
 def winding(self,cyc):
  seq,sig=self.ordered_cycle(cyc)
  w=np.zeros(3,dtype=int)
  for ei,sign in zip(seq,sig):w-=np.array(OFF[self.edges[ei][3]])*sign
  assert np.all(w%self.L==0)
  return tuple((w//self.L).tolist())
 def contractible_hexagons(self):
  if self.hexagons is None:
   self.hexagons=[]
   for cyc in self.cycles(6):
    if self.winding(cyc)==(0,0,0):
     seq,_=self.ordered_cycle(cyc)
     self.hexagons.append((seq,sum(1<<e for e in cyc)))
  return self.hexagons
 def flippable(self,s):
  out=[]
  for seq,mask in self.contractible_hexagons():
   spins=[(s>>e)&1 for e in seq]
   if all(spins[i]!=spins[(i+1)%6] for i in range(6)):out.append(mask)
  return out
 def flux(self,s):
  ans=[]
  for j in range(3):
   ans.append(sum(1 if (s>>ei)&1 else -1 for ei,(u,v,r,a,b) in enumerate(self.edges) if a==j+1 and r[j]==0))
  return tuple(ans) # 2 Phi_j
 def ice_enumerate(self):
  # only for L=2; 6**(L^3) assignment enumeration
  if self.L!=2:raise ValueError('Enumeration scales as 6^(L^3); only L=2 certified')
  cmasks=[[sum(1<<block[i] for i in ch) for ch in itertools.combinations(range(4),2)] for block in self.Ablocks]
  bmask=[sum(1<<e for e in block) for block in self.Bblocks]
  states=[]
  for x in itertools.product(range(6),repeat=self.Nc):
   s=0
   for i,k in enumerate(x):s|=cmasks[i][k]
   if all((s&mask).bit_count()==2 for mask in bmask):states.append(s)
  return states
 def ring_graph(self,states):
  index={s:i for i,s in enumerate(states)}
  ns=[[] for _ in states]
  for i,s in enumerate(states):
   ns[i]=[index[s^m] for m in self.flippable(s)]
   assert len(ns[i])==len(set(ns[i]))
  return ns


def audit_third_order_local(d):
 """For a chosen actual ice state, enumerate all Q-intermediate two-swap paths;
 match the final Q->P swap for scalar and each flippable hexagon.
 This proves path count for this test configuration, not arbitrary configurations.
 """
 from collections import Counter
 s=d.uniform_ice(); delta=d.charge_energy_units
 first=d.active_swaps(s)
 paths=collections.defaultdict(list)
 for p1 in first:
  s1=s^p1; e1=delta(s1)
  assert e1==1
  for p2 in d.active_swaps(s1):
   s2=s1^p2;e2=delta(s2)
   if e2>0:paths[s2].append((p1,p2,e1,e2))
 target_masks=[0]+d.flippable(s)
 data=[]
 for target_mask in target_masks:
  st=s^target_mask
  hits=[]
  for p3 in d.active_swaps(st):
   s2=st^p3
   if s2 in paths:
    for p1,p2,e1,e2 in paths[s2]:hits.append((e1,e2,p1,p2,p3))
  data.append((target_mask,len(hits),sum(1/(e1*e2) for e1,e2,*_ in hits),Counter((e1,e2) for e1,e2,*_ in hits)))
 return len(first),len(paths),data

def fixed_flippable_ice(d,hex_index=0):
 """Exact integral max-flow construct, one chosen contractible hexagon flippable."""
 import networkx as nx
 seq,_=d.contractible_hexagons()[hex_index]
 fixed={ei:(int(k%2==0)) for k,ei in enumerate(seq)}
 up=[0]*(2*d.Nc)
 for e,k in fixed.items():
  if k:
   u,v,*_=d.edges[e];up[u]+=1;up[v]+=1
 N=nx.DiGraph(); src='source';dst='sink'
 for u in range(d.Nc):N.add_edge(src,u,capacity=2-up[u])
 for j in range(d.Nc,2*d.Nc):N.add_edge(j,dst,capacity=2-up[j])
 for ei,(u,v,*_) in enumerate(d.edges):
  if ei not in fixed:N.add_edge(u,v,capacity=1)
 f,fd=nx.maximum_flow(N,src,dst)
 assert f==sum(2-up[u] for u in range(d.Nc)), (f,sum(2-up[u] for u in range(d.Nc)))
 s=sum(1<<i for i,k in fixed.items() if k)
 for ei,(u,v,*_) in enumerate(d.edges):
  if ei not in fixed and fd[u].get(v,0)==1:s|=1<<ei
 assert d.is_ice(s),d.flippable(s)[0] if d.flippable(s) else None
 assert (s^d.contractible_hexagons()[hex_index][1]) in [s^k for k in d.flippable(s)]
 return s

# Optional state to audit paths
def audit_third_order_for_state(d,s):
 from collections import Counter,defaultdict
 assert d.is_ice(s)
 first=d.active_swaps(s)
 paths=defaultdict(list)
 for p1 in first:
  s1=s^p1; e1=d.charge_energy_units(s1)
  assert e1==1
  for p2 in d.active_swaps(s1):
   s2=s1^p2;e2=d.charge_energy_units(s2)
   if e2>0:paths[s2].append((e1,e2))
 data=[]
 for m in [0]+d.flippable(s):
  t=s^m;h=Counter()
  for p3 in d.active_swaps(t):
   h.update(paths[t^p3])
  data.append((m,sum(h.values()),sum(n/(e1*e2) for (e1,e2),n in h.items()),h))
 return data
