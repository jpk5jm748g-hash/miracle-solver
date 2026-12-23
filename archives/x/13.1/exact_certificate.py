"""Exact rational Pauli algebra and finite-library resource optimization.
All input parameters and bounds are rational; device noise is hypothetical.
This is a symbolic arithmetic certificate, not a hardware/remote solver result.
"""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import json

# Complex coefficients are represented as rational (real, imaginary) pairs.
M={('X','Y'):('Z',1),('Y','Z'):('X',1),('Z','X'):('Y',1),('Y','X'):('Z',-1),('Z','Y'):('X',-1),('X','Z'):('Y',-1)}
def mul_string(p,q):
    phase=0; s=[]
    for a,b in zip(p,q):
        if a=='I':s.append(b)
        elif b=='I':s.append(a)
        elif a==b:s.append('I')
        else:
            c,j=M[a,b];s.append(c);phase+=j
    return ''.join(s),phase%4

def multiply(a,b):
    out=defaultdict(lambda:(F(0),F(0)))
    for p,(ar,ai) in a.items():
        for q,(br,bi) in b.items():
            s,k=mul_string(p,q); r,i=ar*br-ai*bi,ar*bi+ai*br
            r,i=[(r,i),(-i,r),(-r,-i),(i,-r)][k];x,y=out[s];out[s]=(x+r,y+i)
    return {p:c for p,c in out.items() if c!=(0,0)}

def comm(a,b):
    c=multiply(a,b);d=multiply(b,a)
    return {p:(c.get(p,(F(0),F(0)))[0]-d.get(p,(F(0),F(0)))[0],c.get(p,(F(0),F(0)))[1]-d.get(p,(F(0),F(0)))[1]) for p in c.keys()|d.keys()}

def bound(a):return sum(abs(r)+abs(i) for r,i in a.values())
def pauli(n,loc):return ''.join(loc.get(i,'I') for i in range(n))
def ring(twist):
    n=4; A={pauli(n,{i:'Z',(i+1)%n:'Z'}):(F(9,20)*(twist if i==n-1 else 1),F(0)) for i in range(n)}; B={pauli(n,{i:'X'}):(F(7,10),F(0)) for i in range(n)}
    return A,B

def main():
    A,B=ring(-1); C=comm(A,B); a=bound(C)/2; b=bound(comm(A,C))/24+bound(comm(B,C))/12
    eps=F(1,100);eta=F(1,10**6); rows=[]
    for method,c,g,p in [('Lie',a,16,1),('Strang',b,28,2)]:
        for r in range(1,1025):
            alg=c/r**p; total=alg+g*r*eta
            if total<=eps:rows.append((g*r,total,method,r,alg))
    opt=min(rows) if rows else None
    def describe(row):
        return dict(gates=row[0],total_bound=str(row[1]),total_bound_float=float(row[1]),method=row[2],r=row[3],algorithm_bound=str(row[4]))
    data=dict(provenance='exact Fraction algebra; hypothetical memoryless half-diamond bound; no hardware calibration',lie_constant=str(a),strang_constant=str(b),t='1',epsilon=str(eps),per_gate_eta=str(eta),candidate_count=2048,feasible_count=len(rows),minimum_gate_feasible=describe(opt) if opt else None)
    Path(__file__).with_name('exact_certificate.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(data,indent=2))
if __name__=='__main__':main()
