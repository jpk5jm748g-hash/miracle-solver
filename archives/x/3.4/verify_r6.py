"""R6 rational certifications: actual Ising prefix, synthetic tail tests, diagonal obstruction.
Run moments_r6.py and check_moments_r6.py first. No floating optimization or external solver.
The artificial completions are Jacobi measures, not spin-Hamiltonian realizations.
"""
from fractions import Fraction as F
from pathlib import Path
from verify_r5 import jacobi,string,caps,poly_bounds
from verify_r2 import solve
import csv,json,platform
ROOT=Path(__file__).resolve().parent
rows=json.loads((ROOT/'moments_r6.json').read_text()); ms=[F(r['moment']) for r in rows]
bs=jacobi(ms); w,c,r,x=string(bs); N=len(c); assert N==12
old=json.loads((ROOT/'verification_r5.json').read_text())['records']['current']['beta_sq']
assert bs[:len(old)]==list(map(F,old))
res=[]
for eta in map(F,['1/20','1/10','1/4','1/2','1','2','4','8']):
    cn,cd=caps(w,c,eta);lo=ms[0]*eta/cd;hi=ms[0]*eta/cn
    assert (lo,hi)==poly_bounds(ms,eta,N)
    # Independent dense stiffness matrix calculation.
    for free,target in [(False,lo),(True,hi)]:
        d=N+int(free); A=[[F(0) for _ in range(d)] for _ in range(d)]
        for i in range(d): A[i][i]=eta**2*w[i]
        for i in range(N):
            A[i][i]+=c[i]
            if i+1<d:
                A[i+1][i+1]+=c[i];A[i][i+1]-=c[i];A[i+1][i]-=c[i]
        assert ms[0]*eta*solve(A,[1]+[0]*(d-1))[0]==target
    assert lo<=hi
    res.append({'eta':str(eta),'lower_exact':str(lo),'upper_exact':str(hi),'lower':float(lo),'upper':float(hi)})
with (ROOT/'abel_r6.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=res[0]);wr.writeheader();wr.writerows(res)
# Construct tails preserving 24 Jacobi coefficients. Harmonic numbers give rational coefficients squared.
def q(n):return sum((F(1,j) for j in range(1,n+2)),F(0))/(n+1)
def moment(b2,k):
    # Dyck walk, down step from height j contributes b_j^2; up step contributes one.
    a={0:F(1)}
    for _ in range(2*k):
        o={}
        for j,v in a.items():
            if j<len(b2):o[j+1]=o.get(j+1,0)+v
            if j:o[j-1]=o.get(j-1,0)+v*b2[j-1]
        a=o
    return a.get(0,F(0))
s=F(2); cases=[]; checks=0
for gamma,A in [(0,F(1)),(1,F(1,2)),(1,F(1)),(1,F(2)),(2,F(1))]:
    tail=list(bs);weights=list(w);resist=list(r)
    for n in range(N,N+24):
        odd=s*s/q(n)**2;wn=weights[-1];wnext=A*q(n+1)**gamma
        tail.extend([odd,odd*wn/wnext]);weights.append(wnext);resist.append(1/(odd*wn))
        assert weights[-1]*tail[-1]==wn*tail[-2]
        assert resist[-1]*tail[-2]*wn==1
        if n>N and gamma==1: assert weights[-2]==s*s*A*A*resist[-1]
    for k,m in enumerate(ms):assert ms[0]*moment(tail,k)==m;checks+=1
    # Sum_{j>=0} q(j)^2 <= 22, by dyadic blocks: H_m <= j+1 for 2^j<=m<2^(j+1)
    # Actually H_m<=j+2, and sum_{j>=0}(j+2)^2/2^j=22.
    bridge=resist[N];prefixmass=sum(w)
    d={'gamma':gamma,'A':str(A),'common_b_asymptotic_coefficient':str(s/2),'dc_class':('zero' if gamma==0 else 'finite' if gamma==1 else 'infinite')}
    if gamma==0:d['K_over_eta_upper_exact']=str(ms[0]*(x[-1]+bridge+F(22)/(s*s*A)))
    if gamma==1:d['DC_exact']=str(ms[0]/(s*A))
    if gamma==2:d['Drude_lower_exact']=str(ms[0]/(prefixmass+22*A))
    cases.append(d)
# Moving single-defect families, p=1/n^2, z=p. Fixed-p DC always 1.
diag=[]
for n in [4,8,16,32,64,128,256]:
    p=F(1,n*n); lo=F(n*n,n+2);hi=F(n+1,n*n)
    # trial/series lower capacity identities, independent rational check
    assert lo==p/(p*p*(n+1)+F(1,n**4))
    assert hi==p*(n+1/(p*p*n**4))
    diag.append({'n':n,'p':str(p),'weak_link_lower_exact':str(lo),'heavy_mass_upper_exact':str(hi),'weak_link_lower':float(lo),'heavy_mass_upper':float(hi)})
with (ROOT/'diagonal_r6.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=diag[0]);wr.writeheader();wr.writerows(diag)
out={'status':'PASS','python':platform.python_version(),'moments':len(ms),'max_order':2*(len(ms)-1),'orbits':rows[-1]['orbits'],'jacobi_sq':[str(v) for v in bs],'rational_bound_crosschecks':len(res),'completion_moment_checks':checks,'completions':cases,'diagonal':diag,'actual_model_DC':'OPEN','external_solver':'not used'}
(ROOT/'verification_r6.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ['jacobi_sq','diagonal','completions']},indent=2));print([(v['eta'],v['lower'],v['upper']) for v in res]);print(cases)
