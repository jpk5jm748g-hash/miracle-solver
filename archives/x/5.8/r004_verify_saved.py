"""Verify saved Temple certificates without a numerical eigensolver or SciPy."""
import json
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
P=Path(__file__).resolve().parent
old={x['h']:x for x in json.loads((P/'coupled_nuclear_bounds.json').read_text())['rows']}
rows=json.loads((P/'r004_temple.json').read_text())['rows']
assert len(rows)==5
prev=None
for r in rows:
    h=F(r['h']); t=r['trial']; w1,w2=F(t['w1']),F(t['w2']); beta=F(t['beta'])
    assert w1>0 and w2>0 and F(1,50)-h*h/4>0 and beta==F(16,5)
    p={(i,j):F(c) for i,j,c in t['poly']}; assert all(i>=0 and j>=0 and i%2==j%2==0 for i,j in p)
    @lru_cache(None)
    def moment(n,w):
        if n%2:return F(0)
        if n==0:return F(1)
        return F(n-1,2)/w*moment(n-2,w)
    def dot(a,b):return sum(c*d*moment(i+k,w1)*moment(j+l,w2) for (i,j),c in a.items() for (k,l),d in b.items())
    hp={}
    def add(i,j,c):
        if c:hp[i,j]=hp.get((i,j),F(0))+c
    for (i,j),c in p.items():
        if i>=2:add(i-2,j,-c*i*(i-1)/2)
        if j>=2:add(i,j-2,-c*j*(j-1)/2)
        add(i,j,c*(w1*(i+F(1,2))+w2*(j+F(1,2))))
        add(i+2,j,c*(1-w1*w1)/2);add(i,j+2,c*(2-w2*w2)/2)
        add(i+4,j,c/10);add(i,j+4,c/5);add(i+2,j+2,c*h)
    den=dot(p,p); assert den>0
    e=dot(p,hp)/den; v=dot(hp,hp)/den-e*e
    assert e==F(t['mean']) and v==F(t['variance']) and 0<=v and e<beta
    L=e-v/(beta-e); U=e
    assert L==F(t['lower']) and U==F(t['upper'])
    L=max(L,F(old[r['h']]['lower'])); U=min(U,F(old[r['h']]['upper']))
    assert L==F(r['lower']) and U==F(r['upper']) and L<=U
    if prev is not None:assert prev<L
    prev=U
    print('PASS',r['h'],float(L),float(U))
print('5/5 exact saved-polynomial certificates, strictly ordered disjoint intervals')
