"""Exact rational stationary-process memory rank and equivalence witness."""
from fractions import Fraction as F
from pathlib import Path
import json
# Four Pauli coordinates. Matrices and all contractions use exact rationals.
S=[(1,0,0,1),(1,0,0,-1),(1,1,0,0),(1,0,1,0)]
D=[1,-1,-1,1]
def mv(A,v): return tuple(sum((x*y for x,y in zip(r,v)),F(0)) for r in A)
def vm(v,A): return mv(tuple(zip(*A)),v)
def dot(a,b): return sum((x*y for x,y in zip(a,b)),F(0))
def zeros(n): return (F(0),)*n
def addbasis(v,basis):
    w=list(v)
    for i,b in basis:
        k=w[i]; w=[x-k*y for x,y in zip(w,b)]
    i=next((i for i,x in enumerate(w) if x),None)
    if i is None:return False
    basis.append((i,tuple(x/w[i] for x in w))); return True
maps=[]; reset=[]
for e in S:
    for s in S:
        M=tuple(tuple(F(x*y,2) for y in e) for x in s)
        maps.append(tuple(r+zeros(4) for r in M)+tuple(zeros(4)+tuple(D[i]*v for v in r) for i,r in enumerate(M)))
        reset.append(tuple(tuple(F(1+D[i],2)*v for v in r) for i,r in enumerate(M)))
r0=tuple(F(v,2) for v in S[2])*2; r1=tuple(map(F,S[2])); effects=[tuple(F(v,2) for v in e)*2 for e in S]; er=[tuple(F(v,2) for v in e) for e in S]
def closure(seeds,ops,step):
    basis=[]; todo=[]
    for v,l in seeds:
        if addbasis(v,basis):todo.append((v,l))
    for v,l in todo:
        for j,A in enumerate(ops):
            w=step(A,v)
            if addbasis(w,basis):todo.append((w,l+[j]))
    return todo
reach=closure([(r0,[])],maps,mv); obs=closure([(e,[i]) for i,e in enumerate(effects)],maps,lambda A,v:vm(v,A)); H=[[dot(o,r) for r,_ in reach] for o,_ in obs]; bas=[]
for row in H:addbasis(row,bas)
# direct-sum difference, with negative reset effect.
combined=[tuple(r+zeros(4) for r in A)+tuple(zeros(8)+r for r in B) for A,B in zip(maps,reset)]
ce=[a+tuple(-x for x in b) for a,b in zip(effects,er)]
cr=closure([(r0+r1,[])],combined,mv); witnesses=[]
for v,w in cr:
    for j,e in enumerate(ce):
        q=dot(e,v)
        if q:witnesses.append((len(w),w,j,q))
assert witnesses
w=min(witnesses); v=r0; u=r1
for j in w[1]:v=mv(maps[j],v);u=mv(reset[j],u)
assert dot(effects[w[2]],v)-dot(er[w[2]],u)==w[3]
result={'reachable_rank':len(reach),'observable_rank':len(obs),'Hankel_rank':len(bas),'reach_words':[w for _,w in reach],'observable_effect_suffix_labels':[w for _,w in obs],'Hankel_matrix':[[str(x) for x in row] for row in H],'direct_sum_reachable_rank':len(cr),'witness_length':w[0],'witness_operations':w[1],'witness_effect':w[2],'shared_probability':str(dot(effects[w[2]],v)),'reset_probability':str(dot(er[w[2]],u)),'difference':str(w[3]),'alphabet_order':'effect index outer, preparation index inner; 0=|0>, 1=|1>, 2=|+>, 3=|+i>'}
P=Path(__file__).resolve().parents[1]/'data'; (P/'r02_memory_rank.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
