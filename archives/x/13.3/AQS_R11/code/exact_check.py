"""Exact rational checks of the learning residual and end-to-end certificate.
No dependence on NumPy linear algebra; input counts and rounded estimate only.
"""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import csv,json
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'
CYCLE={('X','Y'):'Z',('Y','Z'):'X',('Z','X'):'Y'}
def mul(a,b):
    phase=0; w=[]
    for x,y in zip(a,b):
        if x=='I':w.append(y)
        elif y=='I':w.append(x)
        elif x==y:w.append('I')
        elif (x,y) in CYCLE:phase+=1;w.append(CYCLE[x,y])
        else:phase-=1;w.append(CYCLE[y,x])
    return phase%4,''.join(w)
def iad(terms,A):
    ans={}
    for p,v in terms.items():
        for q,a in A.items():
            phase,w=mul(p,q)
            if phase%2:
                ans[w]=ans.get(w,F(0))+(2 if phase==3 else -2)*v*a
    return {w:v for w,v in ans.items() if v}
def eval_poly(terms,A,t,m,fn):
    a={A:F(1)};res=fn(a);c=F(1)
    for j in range(1,m+1):
        a=iad(terms,a);c*=t/j;res+=c*fn(a)
    return res
def tail(z,m):
    # e^z series tail after degree m, geometric majorant.
    assert z<m+2
    return z**(m+1)/factorial(m+1)/(1-z/F(m+2))
def clip(v):return min(F(1,4),max(F(-1,4),v))
rows=list(csv.DictReader((D/'learning.csv').open())); words=[r['pauli'] for r in rows];n=len(words[0]); p=len(words)
t=F(1,100); x=F(3,100); lam=6*((1-x)**-2-1); assert lam<1
est={w:F(format(float(r['estimate']),'.12f')) for w,r in zip(words,rows)}
truth={w:F(r['synthetic_truth']) for w,r in zip(words,rows)}; target={w:F(r['target']) for w,r in zip(words,rows)}
# log(1400) < 7.25 proven by a finite positive partial sum of exp(7.25).
assert sum((F(29,4)**k/factorial(k) for k in range(31)),F(0))>1400
stat=F(426,10000); assert stat**2>=2*F(29,4)/20_000_000/(2*t)**2
m=12;err=x**(m+1)/(1-x)/(2*t);fp=F(0)
for w,r in zip(words,rows):
    i=next(j for j,c in enumerate(w) if c!='I');A='I'*i+{'X':'Y','Y':'Z','Z':'X'}[w[i]]+'I'*(n-i-1)
    ph,Q=mul(w,A);sgn=1 if ph==3 else -1
    val=eval_poly(est,A,t,m,lambda a:sgn*a.get(Q,F(0)))/(2*t)
    y=(2*F(int(r['positive_count']),int(r['shots']))-1)/(2*t)
    fp=max(fp,abs(est[w]-clip(y-(val-est[w])))+err)
cert=(stat+fp)/(1-lam); radius=F(684,10000);assert cert<=radius
rr={w:abs(est[w]-target[w])+radius for w in words}
K=[[F(0) for _ in range(n)] for _ in range(n)];e=[F(0)]*n
for w,a in target.items():
    s=[i for i,c in enumerate(w) if c!='I']
    for i in s:
        e[i]+=rr[w]
        for j in s:K[i][j]+=2*abs(a)
q=max(map(sum,K)); emax=max(e)
checks=[]
for T in map(F,['.02','.05','.1','.2','.4','.8','1.2']):
    for S in [[0],[0,1]]:
        A=''.join('Z' if i in S else 'I' for i in range(n));fn=lambda a:sum(v for w,v in a.items() if set(w)<=set('IZ'))
        m=30
        d=abs(eval_poly(truth,A,T,m,fn)-eval_poly(target,A,T,m,fn))+tail(2*T*sum(map(abs,truth.values())),m)+tail(2*T*sum(map(abs,target.values())),m)
        v=e[:];cs=T;acc=cs*sum(v[i] for i in S)
        for j in range(1,m+1):
            v=[sum(K[i][k]*v[k] for k in range(n)) for i in range(n)];cs*=T/(j+1);acc+=cs*sum(v[i] for i in S)
        lr=2*(acc+len(S)*emax*T*tail(q*T,m)); globalb=2*T*sum(rr.values());bound=min(F(2),lr,globalb);assert d<=bound
        # decimal strings rounded upward (exact ceiling)
        def ceil(a):
            z=(a.numerator*10**12+a.denominator-1)//a.denominator
            return f'{z//10**12}.{z%10**12:012d}'
        checks.append(dict(time=str(T),observable=A,rigorous_true_error_upper=ceil(d),rigorous_certificate_upper=ceil(bound)))
out={'method':'Exact rational Pauli commutators, exponential tails, rational log and residual bounds','contraction_upper_fraction':str(lam),'stat_radius_upper':'0.0426','fixed_point_residual_upper_decimal':format(float(fp),'.12e'),'fixed_point_residual_upper_fraction':str(fp),'confidence_radius_upper':'0.0684','confidence_radius_fraction':str(radius),'confidence_level':.99,'checks':checks}
(D/'exact_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT RATIONAL CHECK PASSED, radius = 0.0684, trajectories =',len(checks))
