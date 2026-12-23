#!/usr/bin/env python3
"""Independent bitmask implementation and exact Schur/continued-fraction check."""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import json,csv
from verify_r2 import solve,check_positive
ROOT=Path(__file__).resolve().parent

def step(P,a,b,d):
    out=defaultdict(lambda:[0,0])
    for (x,z),(c,e) in P.items():
        x<<=1;z<<=1;n=(x|z).bit_length();yz=(x&z).bit_count()
        for i in range(n):
            for u,v,w in ((0,3<<i,2),(1<<i,0,2),(0,1<<i,1)):
                if ((u&z).bit_count()+(v&x).bit_count())%2==0:continue
                xx,zz=u^x,v^z;ph=((u&v).bit_count()+yz-(xx&zz).bit_count()+2*(v&x).bit_count())%4
                assert ph in (1,3)
                shift=((xx|zz)&-(xx|zz)).bit_length()-1
                assert 0<=shift<=2
                f,g=(d,0) if shift==1 else (a,(shift-1)*b)
                sign=-w if ph==1 else w
                out[(xx>>shift,zz>>shift)][0]+=sign*(c*f-e*g)
                out[(xx>>shift,zz>>shift)][1]+=sign*(c*g+e*f)
    return {k:tuple(v) for k,v in out.items() if any(v)}

R=json.loads((ROOT/'verification_r4.json').read_text());rows=list(csv.DictReader((ROOT/'memory_r4.csv').open()));count=0;tail_count=0
for rec in R['records']:
    a,b,d=rec['phase'];P={(0,3):(d+a,-b),(1,0):(2*d,0),(0,1):(d,0)};den=2*d;ms=[]
    for r in range(len(rec['density_moments'])):
        ms.append(F(sum(c*c+e*e for c,e in P.values()),den*den))
        assert ms[-1]==F(rec['density_moments'][r]);count+=1
        if r+1<len(rec['density_moments']):P=step(P,a,b,d);den*=d
    aa=[v/ms[0] for v in ms];tt=[]
    for n in range(len(aa)-1):
        tt.append(aa[n+1]/aa[1]-sum(aa[j]*tt[n-j] for j in range(1,n+1)))
        assert tt[-1]==F(rec['memory_moments'][n]);tail_count+=1
    # Exact rational polynomial trial evaluation independent of the quadratic helper.
    for row in rows:
        if int(row['q'])!=rec['q']:continue
        p=F(row['p']);z=p*F(row['lambda']);n=int(row['degree']);vals=[]
        for s in (0,1):
            G=[[z*z*tt[i+j+s]+tt[i+j+s+1] for j in range(n)] for i in range(n)]
            v=tt[s:s+n];check_positive(G);x=solve(G,v)
            # Evaluate 2 v^T x - x^T G x exactly.
            vals.append(2*sum(c*u for c,u in zip(x,v))-sum(x[i]*G[i][j]*x[j] for i in range(n) for j in range(n)))
        scale=ms[1]/ms[0]/p
        assert F(row['lower_exact'])==scale*z*vals[0]
        assert F(row['upper_exact'])==scale*(1-vals[1])/z
print('PASS',count,tail_count,len(rows))
(ROOT/'independent_r4.json').write_text(json.dumps({'status':'PASS','independent_bitmask_density_moments':count,'independent_tail_recurrence_moments':tail_count,'exact_rational_bound_pairs':len(rows),'note':'Independent Pauli multiplication and tail recurrence; same exact linear-system utility for trial search, explicit residual evaluation.'},indent=2)+'\n')
# Verify the singular-diagonal theorem's finite Gram hypotheses.
from verify_r2 import quadratic
s=[F(x,2) for x in json.loads((ROOT/'verification_r3.json').read_text())['moments']]
limits=[]
for n in range(1,10):
    check_positive([[s[i+j] for j in range(n+1)] for i in range(n+1)])
    check_positive([[s[i+j+1] for j in range(n)] for i in range(n)])
    G=[[s[i+j] for j in range(1,n+1)] for i in range(1,n+1)];check_positive(G)
    d=1-quadratic(G,s[1:n+1]);assert d>0;limits.append({'degree':n,'d_exact':str(d),'pU_lambda1_exact':str(F(8,9)*d)})
# Independent exact evaluation of the stored span-nine trial.
def pack(st):
    return (sum((u in (1,2))<<i for i,u in enumerate(st)),sum((u in (2,3))<<i for i,u in enumerate(st)))
t=json.loads((ROOT/'drude_r4.json').read_text());X={}
for st,c in t['coefficients'].items():
    st=tuple(map(int,st));assert st<st[::-1] and len(st)<=9 and st.count(2)%2==0
    X[pack(st)]=(c,0);X[pack(st[::-1])]=(-c,0)
AX=step(X,1,0,1);assert all(e==0 for c,e in AX.values());R={k:-c for k,(c,e) in AX.items()}
for st,c in (((2,3),1),((3,2),-1)):
    k=pack(st);R[k]=R.get(k,0)+c*t['scale']
val=F(sum(c*c for c in R.values()),t['scale']**2);assert val==F(t['exact'])
p=ROOT/'independent_r4.json';res=json.loads(p.read_text());res.update({'strict_zero_momentum_gram_degrees':9,'diagonal_limits':limits,'span9_drude_exact':str(val),'span9_drude_independent_check':'PASS'});p.write_text(json.dumps(res,indent=2)+'\n');print('PASS span9 Drude residual:',val)
