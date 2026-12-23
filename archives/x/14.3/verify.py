"""Supplemental local checks: interval endpoint signs, lumped saturation and heat transport."""
import json, math
from pathlib import Path
import mpmath as mp
from solver import *
mp.iv.dps=50
I=lambda x:mp.iv.mpf(str(x))
kI=I('0.00008617333262145'); dI=I('0.035'); EpI=I('1.215'); EfI=I('1.24125'); qI=I('0.999'); eI=I('0.9'); etaI=qI*eI/(1-qI*(1-eI)); aI=I('2'); bI=I('0.0002'); LI=I('0.5'); mI=I('0.001')
def iv_funcs(T):
    r=aI/(1+mp.iv.exp(dI/(kI*T))); D=1-mp.iv.exp(-(r+bI)*LI); w=(1-D)*mI
    opt=etaI*EfI/EpI*r/(r+bI)-1
    loadI=I('.001')+I('.00001')*(300-T)+I('.01')*I('5.670374419e-8')*I('0.00015')*(300**4-T**4)
    return D,w,opt,loadI
D,w,_,_=iv_funcs(I(100)); cfix=D+w
def iv_net(T,c=None):
    D,w,o,H=iv_funcs(I(T)); loss=D+w
    f=D/loss if c is None else c*D/(1-mp.iv.sqrt((1-c)*(1-loss)))**2
    return 20*f*o-H
def signcheck(a,b,f):
    x,y=f(a),f(b); assert x.b<0 and y.a>0
    return {'lo_K':a,'hi_K':b,'lo_interval':str(x),'hi_interval':str(y)}
mat=signcheck('76.39367988','76.39367990',lambda T:iv_funcs(I(T))[2]); adaptive=signcheck('76.56402994','76.56402996',iv_net); fixed=signcheck('76.62024350','76.62024352',lambda T:iv_net(T,cfix))
# Illustrative lumped saturation, spatially uniform intensity, photon energy in J.
qe=1.602176634e-19; xsec=1e-24; tau=1e-3; beam=25e-6
# p = upper ground population conditional on not excited; stimulated emission included.
def sat(T):
    p=active(T)/a0
    def calc(P):
        s=(1+p)*xsec*P*tau/(beam*Ep*qe)
        r=active(T)/(1+s)
        D=-math.expm1(-(r+b)*L); w=(1-D)*m
        return D,w,r,s
    low,hi=0.,Pin/(-math.expm1(-b*L)+(math.exp(-b*L))*m)*1.01
    for _ in range(100):
        P=(low+hi)/2; D,w,r,s=calc(P)
        if P*(D+w)>Pin: hi=P
        else:low=P
    P=(low+hi)/2; D,w,r,s=calc(P); cool=P*D*(eta*Ef/Ep*r/(r+b)-1)
    return P,s,cool,cool-heat(T),D+w
satroot=bisect(lambda T:sat(T)[3],50,300)
# Nonlinear saturation is a lumped model, not a full spatial Maxwell solution.
# Steady 1D conduction: source is a normalized axial Gaussian sink, end heat matches sink.
# Coordinate x=0..ell, T'' = Q*g(x)/(kappa*area). Cell-average source from erf integral.
ell=.005; area=25e-6; kap=5.; sg=.001; Q=Pin*ring(100)[0]*optical(100)
normal=math.erf(ell/(2*math.sqrt(2)*sg))
def F(x):return (math.erf((x-ell/2)/(math.sqrt(2)*sg))+normal)/(2*normal)
def flux(x):return Q*(.5-F(x)) # +x conducted watts
# Exact primitive of erf, gradient -flux/(kA); min at center, max at ends.
def prim(y):return y*math.erf(y/(math.sqrt(2)*sg))+sg*math.sqrt(2/math.pi)*math.exp(-y*y/(2*sg*sg))
exact_span=Q*(prim(ell/2)-prim(0))/(2*normal*kap*area)
spatial=[]
for N in [20,40,80,160,320]:
    dx=ell/N; faces=[flux(i*dx) for i in range(N+1)]; temp=[0.]
    for i in range(1,N):temp.append(temp[-1]-dx*faces[i]/(kap*area))
    # extrapolate half-cell trapezoidal flux integration to endpoints & center (even N)
    left=temp[0]+dx*(faces[0]+flux(dx/2))/(4*kap*area)
    center=temp[N//2-1]-dx*(flux(ell/2-dx/2)+faces[N//2])/(4*kap*area)
    span=left-center
    residual=max(abs((faces[i+1]-faces[i])+Q*(F((i+1)*dx)-F(i*dx))) for i in range(N))
    spatial.append(dict(N=N,span_K=span,abs_error_K=abs(span-exact_span),conservation_W=residual))
res=dict(mat_interval=mat,adaptive_interval=adaptive,fixed_interval=fixed,saturation_root_K=satroot,saturation_at100=sat(100),saturation_at_root=sat(satroot),linear_at100_circulating_W=Pin/ring(100)[3],thermal_span_exact_K=exact_span,thermal_spatial=spatial)
Path('verification.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
# Monotone-function integral enclosure (uses exact rational grid points and interval operations).
# N(T) is increasing above MAT under adaptive critical coupling; C(T) is increasing.
def enclose_time(target,N=2000):
    t=I(target); h=(300-t)/N
    def ci(x):return I('0.3')*x**3/(x**3+100**3)
    def ni(x):
        D,w,o,H=iv_funcs(x);return 20*D/(D+w)*o-H
    lower=I(0); upper=I(0); x=t; cx=ci(x); nx=ni(x)
    for j in range(1,N+1):
        y=t+j*h;cy=ci(y);ny=ni(y)
        lower+=h*cx/ny;upper+=h*cy/nx
        x,cx,nx=y,cy,ny
    return {'N':N,'lower':str(lower.a),'upper':str(upper.b)}
res['time100_enclosure']=enclose_time(100)
res['time90_enclosure']=enclose_time(90)
# Independent pointwise box, chosen (not measured) uncertainties at 100 K.
rlo=active(100)*.95; blo=b*1.2; qlo=.9988; elo=.85; eflo=Ef-.001
eloext=qlo*elo/(1-qlo*(1-elo)); Dlo=-math.expm1(-(rlo+blo)*L)
# At fixed r lower bound with b larger: total absorption rises, efficiency drops; use separate bounds.
Dmin=-math.expm1(-(rlo+b*.8)*L); fmin=Dmin/(Dmin+(1-Dmin)*m)
optlo=eloext*eflo/Ep*rlo/(rlo+blo)-1
res['box100']={'eta_ext_min':eloext,'optical_eff_min':optlo,'cold_fraction_min':fmin,'net_lower_W':Pin*fmin*optlo-heat(100)}
Path('verification.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps({k:res[k] for k in ('time100_enclosure','time90_enclosure','box100')},indent=2))
