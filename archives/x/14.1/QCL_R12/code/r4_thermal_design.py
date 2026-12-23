"""Exact rationalized finite-design / continuous thermal resistance certificate.
Full-active rectangular TE10 guide, symmetric mirror, uniform heating, two equal Robin sinks.
Only frozen R3 kinetic coefficients and piecewise affine temperature interpolation.
"""
from fractions import Fraction as F
import json,itertools,math
from pathlib import Path
import numpy as np
from scipy.constants import e,h,c,mu_0
from r3 import steady,CFG,D

R=lambda x:F(float(x))
K=F(3); KHI=F(6); RBLO=F(1,100000000); RBHI=F(1,10000000)
SINK=F(77); LP=F(2709,100)*F(1,10**9); VP=F(255,100000)*F(2709,100)
RS=F(45,10**9); VC=F(1,2); JMAX=F(5*10**7)
TEMPS=list(map(F,[77,150,261,300])); NS=R(e)*F(450000000000000)*10**12

def coefficients(v):
    ed=np.array(v['edge_table']);p,j,*_=steady(ed,v['nstates']);a,b=v['chosen']['a'],v['chosen']['b'];w=p[a]-p[b];p1,j1,*_=steady(ed,v['nstates'],(a,b,1.));kap=w/(p1[a]-p1[b])-1
    # j=j0 + slope*(1-y/g0); photons = (d0/kappa)*(1-y/g0)
    assert kap>0 and w>0
    return dict(j0=R(j),dj=R((j1-j)*(1+kap)/kap),phot=R(w/kap),g0=R(v['chosen']['gain_cm']),E=R(v['chosen']['gap_eV']))

def guide(w,t,f):
    k=2*math.pi*f*3.6/c;kc=math.pi/w;beta=math.sqrt(k*k-kc*kc);rs=math.sqrt(math.pi*f*mu_0/4.1e7);omega=2*math.pi*f
    return R(2*rs*(k*k/(omega*mu_0*beta*t)+2*kc*kc/(omega*mu_0*beta*w))/100)

def nodes(N,w,x,coeff):
    t=N*LP
    out=[]
    for v in coeff:
        ai=guide(float(w),float(t),float(v['E'])*e/h);y=ai+x;m=v['g0']-y
        z=max(F(0),m/v['g0']);j=NS*(v['j0']+v['dj']*z);P=N*NS*v['E']*v['phot']*z*x/y;Pin=j*(N*VP+VC+RS*j);H=Pin-P
        assert j>0 and H>=0 and Pin>0
        out.append((j,P,Pin,H,m,ai))
    return out

def exact_case(N,w,l,x,coeff):
    t=N*LP; A=w*l;lo=t/(8*KHI)+RBLO/2;hi=t/(8*K)+RBHI/2
    vs=nodes(N,w,x,coeff)
    # thermal residual increases strictly for every R in [lo,hi]
    slopes=[(vs[i+1][3]-vs[i][3])/(TEMPS[i+1]-TEMPS[i]) for i in range(3)]
    if any(1-hi*max(F(0),a)<=0 for a in slopes):return None,'noncontractive'
    if TEMPS[-1]-SINK-hi*vs[-1][3]<0:return None,'too_hot'
    def at(r):
        f=[T-SINK-r*v[3] for T,v in zip(TEMPS,vs)];i=next(i for i in range(3) if f[i]<=0<=f[i+1]);z=-f[i]/(f[i+1]-f[i]);v=tuple(a+z*(b-a) for a,b in zip(vs[i],vs[i+1]));T=TEMPS[i]+z*(TEMPS[i+1]-TEMPS[i]);assert T-SINK==r*v[3];return T,v,i
    T0,v0,i0=at(lo);T1,v1,i1=at(hi);assert T0<=T1
    # require every touched segment to have above threshold endpoints; no spurious interpolated threshold
    if any(vs[i][4]<=0 or vs[i][0]>JMAX for i in range(i0,i1+2)):return None,'no_gain_or_current'
    vals=[(T0,v0),(T1,v1)]+[(T,v) for T,v in zip(TEMPS,vs) if T0<T<T1];worst=min(v[1]/v[2] for T,v in vals);best=max(v[1]/v[2] for T,v in vals)
    # maximum admissible sink for same interpolation and all resistance: monotone residual.
    Tsmax=min(TEMPS[i]-hi*vs[i][3] for i in [i1+1]) # local certified upper endpoint, not global device Tmax
    out=dict(N=N,width_um=float(w*10**6),length_mm=float(l*1000),alpha_out_cm=float(x),reflectivity=math.exp(-float(x*l*100)),thickness_um=float(t*10**6),R_area_low=float(lo),R_area_high=float(hi),R_KW_low=float(lo/A),R_KW_high=float(hi/A),T_low=float(T0),T_high=float(T1),eta_worst=float(worst),eta_best=float(best),eta_worst_exact=str(worst),eta_best_exact=str(best),P_low_W=float(A*min(v[1] for T,v in vals)),P_high_W=float(A*max(v[1] for T,v in vals)),Pin_high_W=float(A*max(v[2] for T,v in vals)),J_high_kAcm2=float(max(v[0] for T,v in vals)/10**7),max_heat_W=float(A*max(v[3] for T,v in vals)),min_gain_margin_cm=float(min(v[4] for T,v in vals)),stability_margin=float(min(1-hi*max(F(0),a) for a in slopes)),segment_low=i0,segment_high=i1,local_sink_upper_K=float(Tsmax))
    return out,'ok'

if __name__=='__main__':
    co=[coefficients(v) for v in json.loads((D/'r3_opt_cases.json').read_text())];rows=[];counts={};best=None;best_power=None
    for N,w,l,x in itertools.product([60,80,100,120,140,160,180,200,220,240,260,280,300,320,340,369],[25,50,100],[.25,.5,1,2,3],range(1,31)):
        w=F(w,10**6);l=F(str(l))/1000;x=F(x); # mirror constraint using conservative rational loss-length interval instead of irrational exact boundaries
        # 0.11 <= alpha L <= 0.69 -> reflectivities ~0.502..0.896
        if not F(11,100)<=x*l*100<=F(69,100):continue
        v,why=exact_case(N,w,l,x,co);counts[why]=counts.get(why,0)+1
        if v:
            rows.append(v)
            if best is None or F(v['eta_worst_exact'])>F(best['eta_worst_exact']):best=v
            if best_power is None or v['P_low_W']>best_power['P_low_W']:best_power=v
    assert best
    # robustness in K/RB exact, geometry/loss finite. Tie duplicate lengths expected.
    ans={'counts':counts,'k_range_WmK':[3,6],'rb_each_m2KW':[1e-8,1e-7],'sink_K':77,'best_robust_WPE':best,'best_robust_power':best_power,'rows':rows,'coefficients':[{k:str(z) for k,z in v.items()} for v in co]}
    (D/'r4_thermal_design.json').write_text(json.dumps(ans,indent=2));print(counts, best, '\nPOWER',best_power,flush=True)
