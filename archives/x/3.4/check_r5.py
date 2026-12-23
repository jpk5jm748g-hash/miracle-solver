#!/usr/bin/env python3
"""Independent bitmask and determinant certificate; exact joint Drude projection."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import csv,json,hashlib
from verify_r2 import solve,check_positive
ROOT=Path(__file__).resolve().parent

def pack(s):
    x=z=0
    for i,u in enumerate(s):x|=(u in (1,2))<<i;z|=(u in (2,3))<<i
    return x,z

def act(P):
    out=defaultdict(int)
    for (x,z),v0 in P.items():
        x<<=1;z<<=1;n=(x|z).bit_length();yz=(x&z).bit_count()
        for i in range(n):
            for u,v,w in ((0,3<<i,2),(1<<i,0,2),(0,1<<i,1)):
                if ((u&z).bit_count()+(v&x).bit_count())%2==0:continue
                a,b=u^x,v^z;ph=((u&v).bit_count()+yz-(a&b).bit_count()+2*(v&x).bit_count())%4
                assert ph in (1,3);s=((a|b)&-(a|b)).bit_length()-1
                out[(a>>s,b>>s)]+=(-1 if ph==1 else 1)*w*v0
    return {k:v for k,v in out.items() if v}

def dot(a,b):
    if len(a)>len(b):a,b=b,a
    return sum(v*b.get(k,0) for k,v in a.items())

def det(A):
    M=[list(map(F,row)) for row in A];ans=F(1)
    for i in range(len(M)):
        p=M[i][i];assert p>0;ans*=p
        for j in range(i+1,len(M)):
            f=M[j][i]/p
            for k in range(i+1,len(M)):M[j][k]-=f*M[i][k]
    return ans

def main():
    res=json.loads((ROOT/'verification_r5.json').read_text());J={pack((2,3)):1,pack((3,2)):-1};P=J.copy();ps=[]
    m=res['moments'];mr=list(csv.DictReader((ROOT/'moments_r5.csv').open()))
    for i,mm in enumerate(m):
        assert dot(P,P)==mm==int(mr[i]['moment']);assert len(P)==int(mr[i]['orbits'])
        if i and i%2==0:ps.append(P)
        if i+1<len(m):P=act(P)
    # Exact projection on stored local correctors plus even Krylov columns.
    old=json.loads((ROOT/'drude_r4.json').read_text());X={}
    for st,c in old['coefficients'].items():
        s=tuple(map(int,st));X[pack(s)]=c;X[pack(s[::-1])]=-c
    A=act(X);scale=old['scale'];R={s:-v for s,v in A.items()}
    for s,v in J.items():R[s]=R.get(s,0)+scale*v
    assert F(dot(R,R),scale**2)==F(old['exact'])
    cols=[A]+ps;G=[[dot(x,y) for y in cols] for x in cols];b=[dot(x,J) for x in cols]
    check_positive(G);coeff=solve(G,b);new=F(2)-sum(x*y for x,y in zip(coeff,b));assert 0<=new<=F(old['exact'])
    # Evaluate residual directly after clearing denominators, independent of Gram subtraction.
    from math import lcm
    d=lcm(*(c.denominator for c in coeff));RR=defaultdict(int,{s:d*v for s,v in J.items()})
    for col,c in zip(cols,coeff):
        v=int(c*d)
        for s,x in col.items():RR[s]-=v*x
    assert F(dot(RR,RR),d*d)==new
    joint={'basis':'A X_R4(integer coefficients), A^2 J, A^4 J, ..., A^22 J','coefficients':list(map(str,coeff)), 'base_sha256':hashlib.sha256((ROOT/'drude_r4.json').read_bytes()).hexdigest(),'residual_exact':str(new),'residual':float(new),'previous_exact':old['exact'],'improvement_percent':100*float(1-new/F(old['exact'])),'direct_residual_terms':sum(bool(v) for v in RR.values())}
    (ROOT/'joint_drude_r5.json').write_text(json.dumps(joint,indent=2)+'\n')
    print('joint Drude',float(new),'improvement',joint['improvement_percent'],flush=True)
    data={'current':m};scales={'current':F(1)}
    for rec in json.loads((ROOT/'verification_r4.json').read_text())['records']:
        name='q'+str(rec['q']);data[name]=list(map(F,rec['memory_moments']));a=list(map(F,rec['density_moments']));scales[name]=a[1]/a[0]/F(rec['p'])
    count=0;check=0
    for name,ms in data.items():
        bs=list(map(F,res['records'][name]['beta_sq']));h=list(map(F,res['records'][name]['mass']));r=list(map(F,res['records'][name]['resistance']));
        def mom(j):return F(0) if j%2 else F(ms[j//2])
        ds=[F(1)]
        for n in range(1,len(bs)+2):ds.append(det([[mom(i+j) for j in range(n)] for i in range(n)]))
        for j,b2 in enumerate(bs,1):assert b2==ds[j+1]*ds[j-1]/ds[j]**2;count+=1
        assert h[0]==1
        for j in range(len(r)):
            assert r[j]*bs[2*j]*h[j]==1 and h[j+1]*bs[2*j+1]==h[j]*bs[2*j]
        assert F(res['records'][name]['drude_upper_exact'])==F(ms[0])/sum(h)
        # Independently evaluate capacity using finite SPD tridiagonal stiffness and inverse entry.
        for row in csv.DictReader((ROOT/'string_bounds_r5.csv').open()):
            if row['model']!=name:continue
            N=int(row['N']);eta=F(row['eta']);vals=[]
            for free in (False,True):
                d=N+int(free);M=[[F(0) for j in range(d)] for i in range(d)]
                for j in range(d):M[j][j]=eta**2*h[j]
                for j in range(N):
                    c=1/r[j];M[j][j]+=c
                    if j+1<d:M[j+1][j+1]+=c;M[j][j+1]-=c;M[j+1][j]-=c
                rhs=[F(1)]+[F(0)]*(d-1);v=solve(M,rhs)[0];vals.append(scales[name]*F(ms[0])*eta*v)
            assert vals==[F(row['lower_exact']),F(row['upper_exact'])];check+=1
    assert check==res['bounds_checked']
    (ROOT/'independent_r5.json').write_text(json.dumps({'status':'PASS','independent_bitmask_moments':len(m),'independent_hankel_determinant_coefficients':count,'independent_stiffness_bound_pairs':check,'joint_drude':joint},indent=2)+'\n')
    print('PASS',len(m),count,check,flush=True)
if __name__=='__main__':main()
