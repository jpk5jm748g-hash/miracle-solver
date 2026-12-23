"""Integer/rational checks for rational counterparts of the geometry, Lindblad and shared-shot cases.
Geometry perturbations are the R1 seeded draws rounded to 12 decimal places and exported.
No raw hardware data. All certificate inequalities use exact arithmetic.
"""
from fractions import Fraction as F
from math import factorial,lcm,isqrt
from pathlib import Path
import csv,json,numpy as np
from verify import graph,word
from exact_check import iad,mul,tail
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; R=10**12

def up(x): return F(-(-(x*R).numerator//(x*R).denominator),R)
def down(x): return F((x*R).numerator//(x*R).denominator,R)
def support(w): return [i for i,c in enumerate(w) if c!='I']
def lower_ledger(n,words,h,r,X,t):
    K=[[F(0)]*n for _ in range(n)];e=[F(0)]*n
    for w,v,b in zip(words,h,r):
        for i in support(w):
            e[i]+=b
            for j in support(w):K[i][j]+=2*abs(v)
    v=e[:];c=t; out=[c*x for x in v]
    for m in range(1,17):
        v=[sum(a*b for a,b in zip(row,v)) for row in K];c*=t/F(m+1);out=[a+c*b for a,b in zip(out,v)]
    lo=min(F(2),2*sum(out[i] for i in X),2*t*sum(r));return lo

def powers(n,fields,bonds,edges,m):
    Q=lcm(*(v.denominator for v in fields+bonds));f=[int(v*Q) for v in fields];j=[int(v*Q) for v in bonds];size=2**n
    flips=[1<<(n-1-i) for i in range(n)]; z=lambda s,i:1-2*bool(s&flips[i])
    diag=[sum(v*z(s,a)*z(s,b) for (a,b),v in zip(edges,j)) for s in range(size)]
    v=[1]+[0]*(size-1);vs=[v]
    for _ in range(m):
        v=[diag[s]*v[s]+sum(a*v[s^b] for a,b in zip(f,flips)) for s in range(size)];vs.append(v)
    return Q,vs

def approx(n,fields,bonds,edges,t,m,powdata):
    Q,vs=powdata; a=t.numerator;b=t.denominator*Q; den=b**m*factorial(m)
    coeff=[a**j*b**(m-j)*(factorial(m)//factorial(j)) for j in range(m+1)]
    re=[sum(((-1)**(j//2))*coeff[j]*vs[j][s] for j in range(0,m+1,2)) for s in range(2**n)]
    im=[sum(((-1)**((j+1)//2))*coeff[j]*vs[j][s] for j in range(1,m+1,2)) for s in range(2**n)]
    p=[x*x+y*y for x,y in zip(re,im)]; z=t*sum(map(abs,fields+bonds)); err=z**(m+1)/factorial(m+1)
    return p,den**2,err*(2+err)

def geometry():
    rng=np.random.default_rng(903); rows=[]; params={};m=32
    for kind in ['T3','Mobius','SolidTorus']:
        n,E=graph(kind); ws=[word(n,[(i,'X')]) for i in range(n)]+[word(n,[(i,'Z'),(j,'Z')]) for i,j in E];h=[F(17,100)]*n+[F(13,100)]*len(E);delta=[F(format(v,'.12f')) for v in rng.uniform(-.012,.012,len(ws))];d=[a+b for a,b in zip(h,delta)]
        params[kind]=dict(words=ws,target=[str(v) for v in h],delta=[str(v) for v in delta]);p0=powers(n,h[:n],h[n:],E,m);p1=powers(n,d[:n],d[n:],E,m)
        for t in map(F,['.05','.15','.30','.60','1']):
            a,da,ea=approx(n,h[:n],h[n:],E,t,m,p0);b,db,eb=approx(n,d[:n],d[n:],E,t,m,p1)
            for X in [[0],[0,1]]:
                signs=[(-1)**sum((s>>(n-1-i))&1 for i in X) for s in range(2**n)]
                val=abs(F(sum(s*v for s,v in zip(signs,a)),da)-F(sum(s*v for s,v in zip(signs,b)),db));err=val+ea+eb;lo=lower_ledger(n,ws,h,list(map(abs,delta)),X,t);assert err<=lo
                rows.append(dict(geometry=kind,time=str(t),support=X,exact_error_upper=str(up(err)),ledger_lower=str(down(lo)),pass_check=True))
    (D/'rational_geometry_parameters.json').write_text(json.dumps(params,indent=2));return rows

def pauli_eval(terms,A,t,m,fn,gamma=F(0)):
    p={A:F(1)};c=F(1);val=fn(p)
    for j in range(1,m+1):
        new=iad(terms,p)
        if gamma:
            for w,v in p.items():
                if w[-1] in 'XY':new[w]=new.get(w,F(0))-2*gamma*v
        p={w:v for w,v in new.items() if v};c*=t/F(j);val+=c*fn(p)
    z=t*(2*sum(map(abs,terms.values()))+2*gamma)
    return val,tail(z,m)

def lindblad():
    ws=['XII','IXI','IIX','ZZI','IZZ'];h=list(map(F,['.17','.17','.17','.13','.13']));r=list(map(F,['.003','.001','.002','.004','.001']));gamma=F('.012');truth=dict(zip(ws,[a+b for a,b in zip(h,r)]));target=dict(zip(ws,h));fn=lambda p:sum(v for w,v in p.items() if set(w)<=set('IZ'));rows=[]
    for t in map(F,['.05','.2','.5','1']):
        for A in ['ZII','IIZ','ZIZ']:
            a,ea=pauli_eval(target,A,t,24,fn);b,eb=pauli_eval(truth,A,t,24,fn,gamma);err=abs(a-b)+ea+eb;lo=lower_ledger(3,ws+['IIZ'],h+[F(0)],r+[gamma],support(A),t);assert err<=lo
            rows.append(dict(time=str(t),observable=A,exact_error_upper=str(up(err)),ledger_lower=str(down(lo)),pass_check=True))
    return rows

def shared():
    ws=['XII','IXI','IIX','ZZI','IZZ'];terms=dict(zip(ws,map(F,['.18','-.1','.17','.22','-.19'])));t=F('.2');rows=[]
    assert sum((F(7)**j/factorial(j) for j in range(31)),F(0))>1000
    for a in csv.DictReader((D/'shared_shots.csv').open()):
        w=a['pauli'];i=support(w)[0];A='I'*i+{'X':'Y','Y':'Z','Z':'X'}[w[i]]+'I'*(2-i);phase,Q=mul(w,A);sgn=1 if phase==3 else -1
        val,err=pauli_eval(terms,A,t,22,lambda p:sgn*p.get(Q,F(0)));M=int(a['shots_shared']);weight=3**(len(support(w))+1);mean=F(a['weighted_mean']);signed_count=mean*M/weight;matched=int(a['matched']);assert signed_count.denominator==1 and abs(signed_count)<=matched and (matched-int(signed_count))%2==0
        upper=abs(mean-val)+err;rad2=F(weight**2*14,M);assert upper*upper<=rad2
        rows.append(dict(word=w,exact_mean_error_upper=str(up(upper)),stat_radius_squared_upper=str(rad2),matched=matched,signed_count=int(signed_count),pass_check=True))
    return rows
if __name__=='__main__':
    ans={'geometry':geometry(),'lindblad':lindblad(),'shared':shared(),'provenance':'Rationalized synthetic geometry data; exact Lindblad parameters and stored synthetic shared count means; all inequalities rational. Statistical coverage is conditional on specified sampling model.'};(D/'exact_interfaces.json').write_text(json.dumps(ans,indent=2));print({k:len(v) for k,v in ans.items() if isinstance(v,list)})
