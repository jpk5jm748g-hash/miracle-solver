"""Exact interval branch and bound for continuous mirror loss, finite N,width,length set.
Upper bound relaxes some feasibility conditions; lower uses exact_case.
All interval arithmetic is Fraction on frozen binary64 node coefficients.
"""
from fractions import Fraction as F
import itertools,heapq,json
from r4_thermal_design import *

def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def mul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def scale(x,a):return mul((x,x),a)
def div(a,b):
    assert b[0]>0
    return mul(a,(1/b[1],1/b[0]))
def mix(a,b,t):
    # affine in t, endpoints of a,b,t box suffice
    v=[(1-z)*x+z*y for x in a for y in b for z in t];return min(v),max(v)

def prep(N,w,co):
    t=N*LP;g=[dict(v,ai=guide(float(w),float(t),float(v['E'])*e/h)) for v in co];return g,t/(8*KHI)+RBLO/2,t/(8*K)+RBHI/2

def upper(N,g,lo,hi,x):
    out=[]
    for v in g:
        y=add((v['ai'],v['ai']),x);z=tuple(max(F(0),1-a/v['g0']) for a in y[::-1]);j=scale(NS,add((v['j0'],v['j0']),scale(v['dj'],z)))
        # outcoupling fraction x/(ai+x) increasing, rather than naive interval division
        frac=tuple(a/(v['ai']+a) for a in x);P=scale(N*NS*v['E']*v['phot'],mul(z,frac));Pin=mul(j,add((N*VP+VC,N*VP+VC),scale(RS,j)));H=sub(Pin,P);H=(max(F(0),H[0]),H[1]);out.append((P,Pin,H))
    # if slope condition impossible, all designs in this cell fail
    for i in range(3):
        if hi*(out[i+1][2][0]-out[i][2][1])>=TEMPS[i+1]-TEMPS[i]:return F(0)
    vals=[]
    for r in (lo,hi):
        f=[sub((T-SINK,T-SINK),scale(r,v[2])) for T,v in zip(TEMPS,out)]
        if f[-1][1]<0:return F(0)
        ub=F(0)
        for i in range(3):
            if f[i][0]>0 or f[i+1][1]<0:continue
            A=(max(F(0),-f[i][1]),max(F(0),-f[i][0]));B=(max(F(0),f[i+1][0]),max(F(0),f[i+1][1]))
            tlo=A[0]/(A[0]+B[1]) if A[0]+B[1]>0 else F(0)
            thi=A[1]/(A[1]+B[0]) if A[1]+B[0]>0 else F(1)
            p=mix(out[i][0],out[i+1][0],(tlo,thi));pin=mix(out[i][1],out[i+1][1],(tlo,thi));assert pin[0]>0
            ub=max(ub,p[1]/pin[0])
        vals.append(ub)
    return min(vals)

def choose_length(x):
    return next((l for l in [F(1,4000),F(1,2000),F(1,1000),F(1,500),F(3,1000)] if F(11,100)<=100*l*x<=F(69,100)),None)
if __name__=='__main__':
    data=json.loads((D/'r4_thermal_design.json').read_text());co=[{k:F(v) for k,v in x.items()} for x in data['coefficients']];best=data['best_robust_WPE'];lb=F(best['eta_worst_exact']);heap=[];count=0;evals=0;pruned=F(0);tol=F(1,100000) # 0.001 percentage point
    cache={}
    def push(N,w,a,b):
        global count,pruned,evals
        g,lo,hi=cache[N,w];u=upper(N,g,lo,hi,(a,b));evals+=1
        if u>lb+tol:
            count+=1;heapq.heappush(heap,(-float(u),count,N,w,a,b,u))
        else:pruned=max(pruned,u)
    # mirror intervals overlap; exact union [1,27.6] after intersection with [1,30].
    for N,w in itertools.product([60,80,100,120,140,160,180,200,220,240,260,280,300,320,340,369],[25,50,100]):
        w=F(w,10**6);cache[N,w]=prep(N,w,co);push(N,w,F(1),F(138,5))
    splits=0
    while heap and splits<25000:
        _,_,N,w,a,b,u=heapq.heappop(heap)
        if u<=lb+tol:pruned=max(pruned,u);continue
        m=(a+b)/2
        for x in [m,b]:
            l=choose_length(x);assert l
            q,why=exact_case(N,w,l,x,co)
            if q and F(q['eta_worst_exact'])>lb:best=q;lb=F(q['eta_worst_exact']);best['alpha_out_exact']=str(x)
        push(N,w,a,m);push(N,w,m,b);splits+=1
    ub=max([lb,pruned]+[x[-1] for x in heap]);result={'lower':float(lb),'upper':float(ub),'lower_exact':str(lb),'upper_exact':str(ub),'gap':float(ub-lb),'requested_gap':float(tol),'splits':splits,'interval_evaluations':evals,'remaining_cells':len(heap),'best':best,'scope':'48 discrete stage-width tuples, 5 discrete lengths, continuous mirror loss, entire declared thermal resistance interval, rationalized node surrogate'}
    (D/'r4_continuous.json').write_text(json.dumps(result,indent=2));print({k:v for k,v in result.items() if k not in ['lower_exact','upper_exact','best']},best,flush=True)
