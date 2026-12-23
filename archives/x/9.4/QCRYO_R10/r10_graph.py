#!/usr/bin/env python3
"""Exact common-charge graph audit, and a passive capacitor-completion blueprint.
No Josephson process or physical package extraction is asserted."""
import csv,json,itertools,math
from fractions import Fraction as F
from pathlib import Path
P=Path(__file__).resolve().parent
V=list(itertools.product(range(4),range(4),range(3))); N=len(V); ids={v:i for i,v in enumerate(V)}
slots=[[(ids[tuple(a)],ids[tuple(b)]) for a,b in s] for s in json.load(open(P/'r05_exact.json'))['schedule']['slots']]
E=[e for s in slots for e in s]; assert len(E)==144 and len(set(tuple(sorted(e)) for e in E))==144
# Ground one node; inverse represents energy on zero-sum charges.
L=[[0]*N for _ in V]
for i,j in E: L[i][i]+=1;L[j][j]+=1;L[i][j]-=1;L[j][i]-=1
assert all(L[i][i]==6 and sum(L[i])==0 for i in range(N))
n=N-1; M=[[F(L[i][j]) for j in range(n)]+[F(i==j) for j in range(n)] for i in range(n)]
for i in range(n):
 p=next(k for k in range(i,n) if M[k][i]);M[p],M[i]=M[i],M[p]; v=M[i][i]; M[i]=[x/v for x in M[i]]
 for j in range(n):
  if i!=j and M[j][i]:
   v=M[j][i];M[j]=[a-v*b for a,b in zip(M[j],M[i])]
G=[r[n:]+[F(0)] for r in M]+[[F(0)]*N]
assert all(sum(F(L[i][k])*G[k][j] for k in range(n))==F(i==j) for i in range(n) for j in range(n))
def gram(e,f):
 i,j=e;k,l=f;return G[i][k]-G[i][l]-G[j][k]+G[j][l]
rxy=next(gram(e,e) for e in E if V[e[0]][0]!=V[e[1]][0]); rz=next(gram(e,e) for e in E if V[e[0]][2]!=V[e[1]][2]);assert sum(gram(e,e) for e in E)==N-1
for e in E:assert gram(e,e)==(rz if V[e[0]][2]!=V[e[1]][2] else rxy)
# Independent Fourier sum, exact eigenvalues for C4 and C3.
lam=[(x,y,z) for x in (0,2,4,2) for y in (0,2,4,2) for z in (0,3,3) if x+y+z]
assert rxy==sum(F(x,x+y+z) for x,y,z in lam)/N and rz==sum(F(z,x+y+z) for x,y,z in lam)/N
slot_stats=[]
for s,es in enumerate(slots):
 K=[[gram(e,f) for f in es] for e in es]; kmax=max(abs(K[i][j]) for i in range(24) for j in range(24) if i!=j);i,j=next((i,j) for i in range(24) for j in range(24) if i!=j and abs(K[i][j])==kmax)
 slot_stats.append(dict(slot=s+1,max_cross_exact=str(kmax),max_cross_GHz=float(100*kmax),max_two_charge_cross_energy_GHz=float(200*kmax),witness_edges=[es[i],es[j]],signed_gram_exact=str(K[i][j])))
 with open(P/f'r10_common_gram_slot{s+1}.csv','w') as f:csv.writer(f).writerows([[str(x) for x in r] for r in K])
# SI constants are exact definitions. Nominal D=100 GHz, four equal branch capacitances per link.
e=F('1.602176634e-19');h=F('6.62607015e-34');D=F(10**11);Cdelta=2*e*e/(h*D); Cb_iso=Cdelta/4; Cb_complete=2*Cb_iso/N
EC=F('0.22311025e9');Cq=e*e/(2*h*EC);Cq_shunt=Cq-(N-1)*Cb_complete
assert Cq_shunt>0
# Complete graph capacitance matrix: on zero-sum subspace L_K=N I.
# Each edge's four equal capacitors; nearest-neighbor edges have tunable Josephson terms in parallel.
assert 2*e*e/(h*4*Cb_complete)*F(2,N)==D
# All disjoint edges orthogonal in the inverse capacitance metric.
for es in slots:
 for a,b in itertools.combinations(es,2):assert not set(a)&set(b)
peak=F('4.717171037e9');Ic_over_pi=4*e*peak
# rational pi enclosure for upper I_c requirement; actual peak may be below bound.
Ic=Ic_over_pi*F('3.141592653589794')
# Blueprint file, pure capacitor topology; nonlinear pulse elements not modeled by this netlist.
active={tuple(sorted(e)) for e in E}; ff=Cb_complete*10**15
with open(P/'r10_cap_completion.cir','w') as f:
 f.write('* R10 IDEAL capacitance-completed 48-qubit module (not an extracted layout)\n* Four equal caps for every pair; Josephson branches on 144 nearest-neighbor links require ideal zero-off control.\n* Floating topology, common gauge must be fixed for an AC simulator. No AC or transient simulation invoked.\n')
 for i in range(N):f.write(f'Cq{i} q{i}p q{i}m {float(Cq_shunt*10**15):.12g}f\n')
 for i,j in itertools.combinations(range(N),2):
  if (i,j) in active:f.write(f'* ACTIVE JJ edge {i} {j}; 4 parallel tunable Josephson branches, not represented as linear inductors\n')
  for a,b in itertools.product('pm',repeat=2):f.write(f'C{i}_{j}_{a}{b} q{i}{a} q{j}{b} {float(ff):.12g}f\n')
 f.write('.end\n')
with open(P/'r10_matchings.csv','w') as f:
 w=csv.writer(f);w.writerow(['slot','qubit_a','qubit_b','coordinate_a','coordinate_b']);w.writerows((k+1,i,j,str(V[i]),str(V[j])) for k,s in enumerate(slots) for i,j in s)
res=dict(N=N,edges=len(E),Rx_exact=str(rxy),Rz_exact=str(rz),Dx_GHz_at_R09_cap=float(100*rxy),Dz_GHz_at_R09_cap=float(100*rz),slots=slot_stats,isolated_Cb_fF=float(Cb_iso*10**15),complete_Cb_fF=float(ff),complete_differential_shunt_fF=float(Cq_shunt*10**15),complete_pair_caps=4*N*(N-1)//2,active_branch_caps=4*len(E),added_passive_caps=4*(N*(N-1)//2-len(E)),Ic_upper_design_nA=float(Ic*10**9),required_Ic_over_Cb_nA_per_fF=float(Ic/Cb_complete/10**6),example_area_nm2_at_50_fF_um2=float(ff/50*10**6),example_Jc_uA_um2=float(Ic*10**6/(ff/50)),scope='Exact graph and ideal uniform capacitance completion on fixed total charge; no physical junction switching, parasitics or fabrication proof.')
(P/'r10_graph.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
