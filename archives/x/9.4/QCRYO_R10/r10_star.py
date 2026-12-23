#!/usr/bin/env python3
"""Exact passive clique-star compression of the capacitance completion.
Each floating star conductor has conserved zero net charge; no stray caps or Josephson links."""
import itertools,random,json,csv
from fractions import Fraction as F
from pathlib import Path
P=Path(__file__).resolve().parent
V=list(itertools.product(range(4),range(4),range(3)));N=len(V);idx={v:i for i,v in enumerate(V)}
E={tuple(sorted((idx[tuple(a)],idx[tuple(b)]))) for s in json.load(open(P/'r05_exact.json'))['schedule']['slots'] for a,b in s}
ALL=set(itertools.combinations(range(N),2));non=ALL-E
# Greedy edge-disjoint clique partition; fixed seeds for reproducibility, not a minimum proof.
def partition(seed):
 rng=random.Random(seed); adj=[set() for i in V]
 for a,b in non:adj[a].add(b);adj[b].add(a)
 out=[]
 while any(adj):
  deg=[len(a) for a in adj]; m=max(deg); a=rng.choice([i for i,d in enumerate(deg) if d==m]);K=[a];cand=adj[a].copy()
  while cand:
   scores={i:len(adj[i]&cand) for i in cand};mx=max(scores.values());b=rng.choice(sorted(i for i in cand if scores[i]==mx));K.append(b);cand&=adj[b]
  K=sorted(K);out.append(K)
  for a,b in itertools.combinations(K,2):adj[a].remove(b);adj[b].remove(a)
 return out
# A pair is cheaper directly (four caps = two star arms per node); use direct for size 2.
best=min((partition(s) for s in range(100)),key=lambda x:(sum(2*len(k) for k in x),len(x)))
assert set(e for k in best for e in itertools.combinations(k,2))==non
assert sum(len(k)*(len(k)-1)//2 for k in best)==len(non)
e=F('1.602176634e-19');h=F('6.62607015e-34');D=F(10**11);cb=e*e/(h*D*N);cq=e*e/(2*h*F('0.22311025e9'))
# star k uses Cstar=2k cb per arm; yields 4cb common pair capacitance.
# For each vertex the original complete graph differential contribution = (N-1) cb.
# Each star adds cb to this capacitance (relative to its replaced clique).
star=[k for k in best if len(k)>2];pair=[k for k in best if len(k)==2]
inc=[sum(i in k for k in star) for i in range(N)];shunts=[cq-(N-1+inc[i])*cb for i in range(N)];assert min(shunts)>0
with open(P/'r10_star_completion.cir','w') as f:
 f.write('* R10 ideal zero-charge star-compressed 48-qubit common capacitance blueprint\n* Floating stars have fixed zero charge. All 144 active bridges require ideal nonlinear switches and calibrated differential shunts.\n* Capacitance-only topology; no solver execution; no stray/pad/layout extraction.\n')
 for i,c in enumerate(shunts):f.write(f'Cq{i} q{i}p q{i}m {float(c*10**15):.12g}f\n')
 for i,j in sorted(E|{tuple(k) for k in pair}):
  if (i,j) in E:f.write(f'* ACTIVE bridge {i} {j}, each branch capacitance includes total JJ and parasitic budget\n')
  for a,b in itertools.product('pm',repeat=2):f.write(f'C{i}_{j}_{a}{b} q{i}{a} q{j}{b} {float(cb*10**15):.12g}f\n')
 for l,k in enumerate(star):
  for i in k:
   for a in 'pm':f.write(f'Cs{l}_{i}_{a} q{i}{a} s{l} {float(2*len(k)*cb*10**15):.12g}f\n')
 f.write('.end\n')
counts={k:sum(len(x)==k for x in best) for k in sorted({len(x) for x in best})}
res=dict(clique_counts=counts,star_count=len(star),direct_nonedge_pairs=len(pair),added_capacitors=sum(2*len(k) for k in star)+4*len(pair),original_added_caps=3936,complete_active_branch_caps=576,star_arm_C_fF_range=[float(2*min(map(len,star))*cb*10**15),float(2*max(map(len,star))*cb*10**15)],shunt_C_fF_range=[float(min(shunts)*10**15),float(max(shunts)*10**15)],cliques=best,scope='Exact passive Schur complement for floating stars fixed at zero charge. Greedy 100-seed clique partition, no combinatorial optimum or physical stray-charge proof.')
(P/'r10_star.json').write_text(json.dumps(res,indent=2));print({k:v for k,v in res.items() if k!='cliques'})
