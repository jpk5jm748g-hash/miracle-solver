"""R08 exact rational model certificate; no experimental data."""
from fractions import Fraction as F
from pathlib import Path
import json,heapq,platform,csv
R=Path(__file__).resolve().parent
B=F('0.4581896448'); CAP=F('0.001'); TARGET=F('0.94896774'); P0=F('0.926776695297')
SCALE=10**24; TOL=F('0.000002')
def floorq(x):return x.numerator*SCALE//x.denominator
def ceilq(x):return -floorq(-x)
def power(x,n):
    lo,hi=floorq(x),ceilq(x);l=u=SCALE
    while n:
        if n&1:l=l*lo//SCALE;u=(u*hi+SCALE-1)//SCALE
        n//=2
        if n:lo=lo*lo//SCALE;hi=(hi*hi+SCALE-1)//SCALE
    return F(l,SCALE),F(u,SCALE)
def bank(h,N):
    lo,hi=power(1-h,N);return 1-hi,1-lo
def herald(l,e,mode):
    r=l*(1-e)
    return l*e/(1-r) if mode=='threshold' else (1-l)*l*e/(1-r)**2
def conditional(l,e,a,mode):
    z=1-a;r=l*(1-e)
    if mode=='threshold':
        A=(1-l)*(1-r);d=(1-l*z)*(1-r*z)
        c0=A*z/d;c1=a*A*(1-l*r*z*z)/d**2
    else:
        A=(1-r)**2;d=1-r*z
        c0=A*z/d**2;c1=a*A*(1+r*z)/d**3
    c2=1-c0-c1
    assert min(c0,c1,c2)>=0
    return c0,c1,c2
def point(l,e,a,N,mode):
    h=herald(l,e,mode);lo,hi=bank(h,N);_,c1,c2=conditional(l,e,a,mode);v=B*c1-c2/2
    return min(lo*v,hi*v),max(lo*v,hi*v),lo*c1,hi*c1,lo*c2,hi*c2,h
def envelope(l,r,e,a,N,mode):
    h0,h1=herald(l,e,mode),herald(r,e,mode);hmax=max(h0,h1);hmin=min(h0,h1)
    if mode=='pnr' and l<=1/(1+e)<=r:hmax=herald(1/(1+e),e,mode)
    bmin=bank(hmin,N)[0];bmax=bank(hmax,N)[1];_,c1,c2=conditional(l,e,a,mode)
    return max(F(0),B*c1-c2/2)*bmax,bmin*c2
def optimize_depth(e,q,t,m,mode,cap):
    a=q*t**m;N=2**m;assert a>=F(1,2)
    incumbent=F(0);arg=F(0);queue=[];serial=0;visits=0;prune_cap=0;discard_upper=F(0)
    def try_point(x):
        nonlocal incumbent,arg
        lo,hi,p1l,p1u,bl,bu,h=point(x,e,a,N,mode)
        if (cap is None or bu<=cap) and lo>incumbent:incumbent=lo;arg=x
    def add(l,r):
        nonlocal serial,prune_cap,discard_upper
        u,bl=envelope(l,r,e,a,N,mode)
        if cap is not None and bl>cap:prune_cap+=1;return
        if u<=incumbent+TOL:discard_upper=max(discard_upper,u);return
        serial+=1;heapq.heappush(queue,(-u,serial,l,r))
    for k in range(1,25):try_point(F(1,2**k));try_point(1-F(1,2**k))
    try_point(1/(1+e));add(F(0),F(1))
    while queue:
        neg,_,l,r=heapq.heappop(queue);u=-neg
        if u<=incumbent+TOL:discard_upper=max(discard_upper,u);break
        x=(l+r)/2;try_point(x);add(l,x);add(x,r);visits+=1
        if visits>250000:raise RuntimeError('interval limit')
    upper=max(incumbent,discard_upper,-queue[0][0] if queue else F(0));assert upper-incumbent<=TOL
    lo,hi,p1l,p1u,bl,bu,h=point(arg,e,a,N,mode)
    return dict(depth=m,leaves=N,pump_lambda=float(arg),pump_lambda_exact=str(arg),herald=float(h),signal_transmission=float(a),p1_lower=float(p1l),p1_upper=float(p1u),beta_lower=float(bl),beta_upper=float(bu),score_lower=float(F(1,2)+incumbent),score_upper=float(F(1,2)+upper),score_lower_exact=str(F(1,2)+incumbent),score_upper_exact=str(F(1,2)+upper),nodes=visits,pruned_bad=prune_cap),incumbent,upper
def optimize(e,q,t,mode,cap):
    best=F(0);bestrow=None;rows=[];m=0;ups=[]
    while True:
        a=q*t**m;tail=B*max(a,F(1,2))
        if best>0 and tail<=best:break
        assert a>=F(1,2)
        row,lo,hi=optimize_depth(e,q,t,m,mode,cap);rows.append(row);ups.append(hi)
        if lo>best:best=lo;bestrow=row
        m+=1
        if m>1000:raise RuntimeError('depth limit')
    upper=max([tail]+ups);assert upper-best<=TOL
    other=[F(r['score_upper_exact']) for r in rows if r['depth']!=bestrow['depth']]+[F(1,2)+tail]
    unique=max(other)<F(1,2)+best;assert unique
    feasible=[r for r in rows if F(r['score_lower_exact'])>=TARGET];first=min(feasible,key=lambda r:r['depth']) if feasible else None
    minimal=first is not None and all(F(r['score_upper_exact'])<TARGET for r in rows if r['depth']<first['depth'])
    return {'mode':mode,'e':float(e),'q':float(q),'t':float(t),'beta_cap':None if cap is None else float(cap),'best':bestrow,'global_score_upper':float(F(1,2)+upper),'global_gap':float(upper-best),'global_score_upper_exact':str(F(1,2)+upper),'global_gap_exact':str(upper-best),'best_depth_unique_certified':unique,'first_depth_omitted':m,'all_omitted_score_upper':float(F(1,2)+tail),'all_omitted_score_upper_exact':str(F(1,2)+tail),'min_planning_depth':first,'min_planning_depth_certified':minimal,'depths':rows}
if __name__=='__main__':
    res=0.;checks=0
    for mode in ('threshold','pnr'):
        for l in (F(1,50),F(1,5),F(1,2),F(4,5)):
            for e in (F(9,10),F(49,50),F(1)):
                for a in (F(3,5),F(9,10),F(99,100)):
                    h=float(herald(l,e,mode));z=1-float(a);a0=float(a);l0=float(l);e0=float(e);js=[0.,0.,0.]
                    for n in range(1,240):
                        w=(1-l0)*l0**n*((1-(1-e0)**n) if mode=='threshold' else n*e0*(1-e0)**(n-1));z0=z**n;z1=n*a0*z**(n-1)
                        for i,x in enumerate((z0,z1,1-z0-z1)):js[i]+=w*x
                    res=max(res,max(abs(j/h-float(c)) for j,c in zip(js,conditional(l,e,a,mode))));checks+=1
    assert res<1e-13
    scenarios=[]
    for mode,e,q,t,cap in [('threshold','1','.995','.999','.001'),('pnr','1','.995','.999','.001'),('threshold','.98','.995','.999','.001'),('pnr','.98','.995','.999','.001'),('threshold','.98','.995','.995','.001'),('pnr','.98','.995','.995','.001'),('threshold','.98','.995','.999','.0005'),('pnr','.98','.995','.999','.0005'),('pnr','.98','.995','.987','.0005')]:
        s=optimize(F(e),F(q),F(t),mode,F(cap));scenarios.append(s);print(mode,e,q,t,s['best']['depth'],s['best']['score_lower'],s['best']['beta_upper'],s['global_gap'],'min',None if s['min_planning_depth'] is None else s['min_planning_depth']['depth'],flush=True)
    output={'scope':'analytic/synthetic; no fabricated apparatus or measurements','python':platform.python_version(),'b_lower_exact':str(B),'beta_cap_exact':str(CAP),'planning_target_exact':str(TARGET),'tolerance_exact':str(TOL),'integer_rounding_scale':SCALE,'finite_sum_checks':checks,'finite_sum_residual':res,'scenarios':scenarios}
    (R/'verification_r08.json').write_text(json.dumps(output,indent=2)+'\n')
    with (R/'source_frontier_r08.csv').open('w',newline='') as f:
        fields=['mode','e','q','t','beta_cap','depth','leaves','pump_lambda','p1_lower','beta_upper','score_lower','score_upper','nodes'];w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for s in scenarios:
            for r in s['depths']:w.writerow({k:({**r,**{k:s[k] for k in ('mode','e','q','t','beta_cap')}})[k] for k in fields})
    print('PASS; finite-sum residual',res,flush=True)
