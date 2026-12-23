"""Exact rational interval upper/lower certificate, continuous ridge width and mirror loss,
all integer stage counts 60..369. Frozen four-node surrogate, rationalized optical constants.
"""
from r4_continuous import add,sub,mul,scale,div,mix
from r4_thermal_design import *
from math import isqrt
import heapq

def sqrtI(v):
    S=10**15;z=isqrt(v.numerator*S*S//v.denominator);return F(z,S),F(z+1,S)

def make_const(v):
    f=R(float(v['E'])*e/h);pi=F('3.141592653589793238462643383279');omega=2*pi*f;k=omega*F(36,10)/R(c);rs=sqrtI(pi*f*R(mu_0)/F(41000000));return omega,k,rs,pi

def ai_at(N,w,con):
    omega,k,rs,pi=con;kc=pi/w;beta=sqrtI(k*k-kc*kc);p=k*k/(N*LP)+2*kc*kc/w
    return div(scale(2*p/(100*omega*R(mu_0)),rs),beta)

def nodal(N,w,x,co,cs):
    out=[]
    for v,c0 in zip(co,cs):
        ai=(ai_at(N,w[1],c0)[0],ai_at(N,w[0],c0)[1]);y=add(ai,x);z=tuple(max(F(0),1-a/v['g0']) for a in y[::-1]);j=scale(NS,add((v['j0'],v['j0']),scale(v['dj'],z)));frac=(x[0]/(ai[1]+x[0]),x[1]/(ai[0]+x[1]));P=scale(N*NS*v['E']*v['phot'],mul(z,frac));Pin=mul(j,add((N*VP+VC,N*VP+VC),scale(RS,j)));H=sub(Pin,P);out.append((P,Pin,(max(F(0),H[0]),H[1]),j,sub((v['g0'],v['g0']),y)))
    return out

def roots(N,out,lower=False):
    lo=N*LP/(8*KHI)+RBLO/2;hi=N*LP/(8*K)+RBHI/2
    for i in range(3):
        h=out[i+1][2][1 if lower else 0]-out[i][2][0 if lower else 1]
        if hi*h>=TEMPS[i+1]-TEMPS[i]:return None if lower else F(0)
    vals=[];segments=[]
    for r in [lo,hi]:
        f=[sub((T-SINK,T-SINK),scale(r,v[2])) for T,v in zip(TEMPS,out)]
        if f[-1][0 if lower else 1]<0:return None if lower else F(0)
        us=[]
        for i in range(3):
            if f[i][0]>0 or f[i+1][1]<0:continue
            A=(max(F(0),-f[i][1]),max(F(0),-f[i][0]));B=(max(F(0),f[i+1][0]),max(F(0),f[i+1][1]));a=A[0]/(A[0]+B[1]) if A[0]+B[1]>0 else F(0);b=A[1]/(A[1]+B[0]) if A[1]+B[0]>0 else F(1);p=mix(out[i][0],out[i+1][0],(a,b));pin=mix(out[i][1],out[i+1][1],(a,b));assert pin[0]>0;us.append(p[0]/pin[1] if lower else p[1]/pin[0]);segments.append(i)
        if not us:return None if lower else F(0)
        vals.append(min(us) if lower else max(us))
    if lower:
        for i in range(min(segments),max(segments)+2):
            if out[i][3][1]>JMAX or out[i][4][0]<=0:return None
            if min(segments)<i<=max(segments):vals.append(out[i][0][0]/out[i][1][1])
    return min(vals)
if __name__=='__main__':
    data=json.loads((D/'r4_thermal_design.json').read_text());co=[{k:F(v) for k,v in x.items()} for x in data['coefficients']];cs=[make_const(v) for v in co];w0=F(25,10**6);w1=F(100,10**6);x0=F(1);x1=F(138,5);tol=F(1,20000);lb=F(0);best=None;heap=[];evals=0;pruned=F(0);seq=0
    def candidate(N,w,x):
        global lb,best
        a=roots(N,nodal(N,(w,w),(x,x),co,cs),True)
        if a is not None and a>lb:lb=a;best=dict(N=N,width_um=float(w*10**6),alpha_out_cm=float(x),width_exact=str(w),alpha_exact=str(x))
    def push(N,w,x):
        global evals,pruned,seq
        u=roots(N,nodal(N,w,x,co,cs));evals+=1
        if u>lb+tol:seq+=1;heapq.heappush(heap,(-float(u),seq,N,w,x,u))
        else:pruned=max(pruned,u)
    for N in range(60,370):candidate(N,w1,x1)
    for N in range(60,370):push(N,(w0,w1),(x0,x1))
    splits=0
    while heap and splits<3000:
        _,_,N,w,x,u=heapq.heappop(heap)
        if u<=lb+tol:pruned=max(pruned,u);continue
        wm=sum(w)/2;xm=sum(x)/2;candidate(N,w[1],xm);candidate(N,wm,x[1]);candidate(N,wm,xm)
        if (w[1]-w[0])/(w1-w0)>(x[1]-x[0])/(x1-x0):push(N,(w[0],wm),x);push(N,(wm,w[1]),x)
        else:push(N,w,(x[0],xm));push(N,w,(xm,x[1]))
        splits+=1
    ub=max([lb,pruned]+[a[-1] for a in heap]);r=dict(lower=float(lb),upper=float(ub),gap=float(ub-lb),lower_exact=str(lb),upper_exact=str(ub),best=best,evaluations=evals,splits=splits,remaining=len(heap),requested_gap=float(tol),scope='integer N 60..369; continuous w=25..100 um, x=1..27.6 cm^-1; frozen four-node surrogate; rationalized optical constants; length cancels with admissible mirror product')
    (D/'r5_opt.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
