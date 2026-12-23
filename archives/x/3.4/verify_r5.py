#!/usr/bin/env python3
"""R5 exact monic Jacobi coefficients, string capacities and moment data.
No numerical fit or external solver; Python integer/Fraction arithmetic only.
"""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import csv,json,platform,sys
from verify_r2 import act,quadratic
ROOT=Path(__file__).resolve().parent

def moment_rows(N=22):
    P={(2,3):1,(3,2):-1}; rows=[]
    for r in range(N+1):
        rows.append({'r':r,'moment':sum(c*c for c in P.values()),'orbits':len(P),'max_support':max(map(len,P))})
        print('moment',r,rows[-1]['orbits'],flush=True)
        if r<N:P=act(P)
    return rows

def jacobi(ms):
    # Monic Gram-Schmidt; odd moments vanish. P_{j+1}=w P_j-beta_j^2 P_{j-1}.
    ms=list(map(F,ms)); polys=[[F(1)]]; norms=[ms[0]]; bs=[]
    def inner(p,q):return sum(a*b*ms[(i+j)//2] for i,a in enumerate(p) for j,b in enumerate(q) if (i+j)%2==0)
    for j in range(1,len(ms)):
        p=[F(0)]+polys[-1]
        if j>1:
            for i,v in enumerate(polys[-2]):p[i]-=bs[-1]*v
        h=inner(p,p);assert h>0
        assert all(inner(p,q)==0 for q in polys)
        bs.append(h/norms[-1]);norms.append(h);polys.append(p)
    return bs

def string(bs):
    h=[F(1)];r=[];c=[];x=[F(0)]
    for i in range(0,len(bs)-1,2):
        c.append(bs[i]*h[-1]);r.append(1/c[-1]);x.append(x[-1]+r[-1]);h.append(h[-1]*bs[i]/bs[i+1])
    return h,c,r,x

def caps(h,c,eta):
    # cut at vertex N: free right boundary versus fixed u_N=0.
    d=eta*eta*h[-2]+c[-1];n=eta*eta*h[-1]
    for i in range(len(c)-1,-1,-1):
        n=eta*eta*h[i]+c[i]*n/(c[i]+n)
        if i<len(c)-1:d=eta*eta*h[i]+c[i]*d/(c[i]+d)
    assert 0<n<=d
    return n,d

def poly_bounds(ms,eta,n):
    vals=[]
    for s in (0,1):
        G=[[eta*eta*ms[i+j+s]+ms[i+j+s+1] for j in range(n)] for i in range(n)]
        vals.append(quadratic(G,ms[s:s+n]))
    return eta*vals[0],(ms[0]-vals[1])/eta

def write_csv(name,rows):
    with (ROOT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    mr=moment_rows();ms=[F(row['moment']) for row in mr];old=json.loads((ROOT/'verification_r3.json').read_text())
    assert ms[:19]==list(map(F,old['moments']))
    write_csv('moments_r5.csv',mr)
    datasets=[('current',ms,F(1))]
    for rec in json.loads((ROOT/'verification_r4.json').read_text())['records']:
        a=list(map(F,rec['density_moments']));p=F(rec['p'])
        datasets.append(('q'+str(rec['q']),list(map(F,rec['memory_moments'])),a[1]/a[0]/p))
    rows=[];bounds=[];records={}
    for name,m,scale in datasets:
        bs=jacobi(m);h,c,r,x=string(bs);mass=F(0)
        for j in range(len(h)):
            mass+=h[j]
            rows.append({'model':name,'n':j,'beta_odd_sq':str(bs[2*j]) if j<len(c) else '', 'beta_even_sq':str(bs[2*j+1]) if j<len(c) else '', 'mass_exact':str(h[j]),'resistance_exact':str(r[j]) if j<len(c) else '', 'position_exact':str(x[j]),'cumulative_mass_exact':str(mass),'mass_resistance_ratio':float(mass/x[j]) if j else '', 'drude_upper':float(m[0]/mass)})
        records[name]={'moment_count':len(m),'beta_sq':list(map(str,bs)), 'mass':list(map(str,h)), 'resistance':list(map(str,r)), 'position':list(map(str,x)), 'drude_upper_exact':str(m[0]/sum(h)),'drude_upper':float(m[0]/sum(h))}
        rates=list(map(F,['1/20','1/10','1/4','1/2','1','2','4','8'])) if name=='current' else [F(4,int(name[1:])**2+1)*i for i in (F(1,2),F(1),F(2))]
        for eta in rates:
            prev=(F(0),m[0]*scale/eta)
            for n in range(1,len(c)+1):
                Cn,Cd=caps(h[:n+1],c[:n],eta);lo=scale*m[0]*eta/Cd;hi=scale*m[0]*eta/Cn
                l,u=poly_bounds(m,eta,n);assert (lo,hi)==(scale*l,scale*u)
                assert prev[0]<=lo<=hi<=prev[1];prev=(lo,hi)
                bounds.append({'model':name,'eta':str(eta),'N':n,'lower_exact':str(lo),'upper_exact':str(hi),'lower':float(lo),'upper':float(hi)})
        print(name,'N',len(c),'mass',float(sum(h)),'resistance',float(x[-1]),'ratio',float(sum(h)/x[-1]),'Drude upper',float(m[0]/sum(h)),flush=True)
    write_csv('string_r5.csv',rows);write_csv('string_bounds_r5.csv',bounds)
    (ROOT/'verification_r5.json').write_text(json.dumps({'status':'PASS: exact rational Jacobi/string identities and matching polynomial bounds','python':sys.version,'platform':platform.platform(),'moments':list(map(int,ms)),'records':records,'bounds_checked':len(bounds)},indent=2)+'\n')
if __name__=='__main__':main()
