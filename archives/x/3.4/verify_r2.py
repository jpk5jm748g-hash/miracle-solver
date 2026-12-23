#!/usr/bin/env python3
"""R2 exact infinite-volume Pauli-orbit algebra and rational variational certificates.
No finite-size extrapolation. Each orbit represents the formal sum of translates.
Run python verify_r2.py. Only figure generation uses floating point.
"""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import csv,json
ROOT=Path(__file__).resolve().parent

def act(p):
    out=defaultdict(int)
    for s,c in p.items():
        l=len(s)
        for x in range(-1,l):
            for q,w in [((3,3),2),((1,),2),((3,),1)]:
                lo=min(0,x); hi=max(l,x+len(q))
                a=[0]*(hi-lo); b=a.copy()
                a[-lo:l-lo]=s; b[x-lo:x-lo+len(q)]=q
                phase=0; t=[]
                for u,v in zip(b,a):
                    if not u or not v: t.append(u or v)
                    elif u==v: t.append(0)
                    else:
                        t.append(6-u-v)
                        phase+=1 if (u,v) in ((1,2),(2,3),(3,1)) else -1
                if phase%2:
                    while t and not t[0]: t.pop(0)
                    while t and not t[-1]: t.pop()
                    out[tuple(t)]+=(-1 if phase%4==1 else 1)*w*c
    return {s:c for s,c in out.items() if c}

def solve(A,b):
    M=[list(map(F,row))+[F(v)] for row,v in zip(A,b)]
    n=len(b)
    for i in range(n):
        j=next(j for j in range(i,n) if M[j][i])
        M[i],M[j]=M[j],M[i]
        z=M[i][i]; M[i]=[v/z for v in M[i]]
        for j in range(n):
            if j!=i:
                z=M[j][i]; M[j]=[u-z*v for u,v in zip(M[j],M[i])]
    x=[row[-1] for row in M]
    assert [sum(F(a)*v for a,v in zip(row,x)) for row in A]==list(map(F,b))
    return x

def quadratic(A,b): return sum(F(x)*y for x,y in zip(b,solve(A,b)))

def check_positive(A):
    # Exact Schur pivots for positive definiteness.
    A=[list(map(F,r)) for r in A]
    while A:
        p=A[0][0]; assert p>0
        A=[[A[i][j]-A[i][0]*A[0][j]/p for j in range(1,len(A))] for i in range(1,len(A))]

def main():
    p={(2,3):1,(3,2):-1}; m=[]; moment_rows=[]
    for r in range(11):
        m.append(sum(c*c for c in p.values()))
        moment_rows.append({'r':r,'moment':m[-1],'orbits':len(p),'max_support':max(map(len,p))})
        if r<10: p=act(p)
    assert m[:3]==[2,2,10]
    def qform(eta,n,s):
        a=eta*eta; b=[m[i+s] for i in range(n)]
        A=[[a*m[i+j+s]+m[i+j+s+1] for j in range(n)] for i in range(n)]
        check_positive(A)
        return quadratic(A,b)
    bounds=[]; drude=[]
    for n in range(1,6):
        G=[[m[i+j] for i in range(1,n+1)] for j in range(1,n+1)]
        check_positive(G)
        v=m[0]-quadratic(G,m[1:n+1]); assert v>=0
        assert not drude or v<=F(drude[-1]['upper_exact'])
        drude.append({'degree':n,'upper_exact':str(v),'upper':float(v)})
    for eta in [F(1,10),F(1,4),F(1,2),F(1),F(2),F(4),F(8)]:
        prev=(F(0),m[0]/eta)
        for n in range(1,6):
            lo=eta*qform(eta,n,0); hi=(m[0]-qform(eta,n,1))/eta
            assert prev[0]<=lo<=hi<=prev[1]; prev=(lo,hi)
            bounds.append({'eta':str(eta),'order':n,'lower_exact':str(lo),'upper_exact':str(hi),'lower':float(lo),'upper':float(hi),'width':float(hi-lo)})
    # Counterexample: same m0,m2,m4 with a zero atom, a gap or continuous density.
    # x=omega^2; uniform component of mass 1/2 on [-1,1] contributes (1/2,1/6,1/10).
    c=[F(1,2),F(1,6),F(1,10)]; x1=F(1,2); x2=(10-c[2]-x1*(2-c[1]))/(2-c[1]-x1*(2-c[0])); w2=(2-c[1]-x1*(2-c[0]))/(x2-x1); w1=2-c[0]-w2
    assert w1>0 and w2>0 and x2>0
    for k,mm in enumerate([2,2,10]):
        assert F(8,5)*(F(0)**k)+F(2,5)*5**k==mm
        assert F(32,17)*F(1,2)**k+F(2,17)*9**k==mm
        assert c[k]+w1*x1**k+w2*x2**k==mm
    for fname,rows in [('moments_r2.csv',moment_rows),('abel_r2.csv',bounds),('drude_r2.csv',drude)]:
        with (ROOT/fname).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary={'status':'PASS (exact integer and rational arithmetic)','moments':m,'drude':drude,'continuous_example':{'x1':str(x1),'x2':str(x2),'w1':str(w1),'w2':str(w2),'dc':'pi/4'},'abel_order5':[b for b in bounds if b['order']==5]}
    (ROOT/'verification_r2.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(6.6,3.5))
    for eta in ['1/4','1/2','1','2']:
        b=[row for row in bounds if row['eta']==eta]
        ax.semilogy([r['order'] for r in b],[r['width'] for r in b],'o-',label=r'$\eta='+eta+'$')
    ax.set(xlabel='Polynomial dimension',ylabel='Certified interval width',xticks=range(1,6));ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(ROOT/'hierarchy.pdf');plt.close(fig)
if __name__=='__main__': main()
