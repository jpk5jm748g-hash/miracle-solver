"""R03 finite-dimensional equilibrium certificate. mpmath.iv, 55 digits.
Exact decimal inputs; binary64 center is encoded by its 17-digit decimal strings.
The interval residual is recomputed, not copied from the finite-volume solver.
An inward box theorem in the manuscript proves existence, uniqueness in the band,
and local thermal stability under fixed input circulation. Not a continuum error bound.
"""
import json, math, sys
from pathlib import Path
import numpy as np
from mpmath import mp,iv
mp.dps=65;iv.dps=55
I=iv.mpf; lo=lambda x:mp.mpf(x.a); hi=lambda x:mp.mpf(x.b)
def bounds(x):
    # Print conservative decimal bounds; the assertions use the full intervals.
    v=max(abs(lo(x)),abs(hi(x)))
    if v==0:return ['0','0']
    sc=mp.power(10,24-int(mp.floor(mp.log10(v))))
    return [mp.nstr(mp.floor(lo(x)*sc)/sc,26),mp.nstr(mp.ceil(hi(x)*sc)/sc,26)]
def absub(x):return max(abs(lo(x)),abs(hi(x)))
def pos(x):return lo(x)>0
A0=I('200'); b=I('.02'); d=I('.035'); k=I('8.617333262145e-5'); Ep=I('1.215'); Ef=I('1.24125'); q=I('.999'); e=I('.9'); eta=q*e/(1-q*(1-e)); g=eta*Ef/Ep-1; Is0=Ep*I('1.602176634e-19')/I('1e-27')
a=I('.024'); w=I('.0072'); L=I('.005'); P=I('1715.0733788658429'); mirror=I('.003'); kap=I('5'); eps=I('.01'); sigma=I('5.670374419e-8'); G=I('1e-5'); load=I('.001'); Th=I('300'); surface=2*a*a+4*a*L
Tc=np.load('r03_certificate_center.npy'); N,_,Nz=Tc.shape; dx=a/N; dz=L/Nz; V=dx*dx*dz; area=dx*dx
T=[[[I(format(Tc[i,j,z],'.17g')) for z in range(Nz)] for j in range(N)] for i in range(N)]
# erf Taylor remainder for x>=0. Beyond term 100, term magnitudes decrease
# because x^2<=50/9 and term ratio <=x^2/(n+1). Use symmetric remainder.
def erf_iv(x):
    if hi(x)<=0:return -erf_iv(-x) if lo(x)<0 else I(0)
    if lo(x)<0: raise ValueError('unexpected signed interval')
    total=I(0); term=x
    for n in range(100):
        total+=term/(2*n+1);term=-term*x*x/(n+1)
    rem=absub(term/201);return 2/iv.sqrt(iv.pi)*(total+I([-rem,rem]))
# use symmetry at exact center rather than a near-zero interval.
edges=[I(0) if 2*i==N else erf_iv(iv.sqrt(2)*a*(I(i)/N-I('.5'))/w) for i in range(N+1)]
weights=[(edges[i+1]-edges[i])/2 for i in range(N)]
def pop(t):return 1/(1+iv.exp(d/(k*t)))
# rigorous bracket, using high-precision ordinary arithmetic solely to find it.
def step(J,t):
    pp=pop(t); aa=A0*pp; ss=Is0/(1+pp); u=J/ss; A=aa+b
    am,um,Am,bm,dm=[mp.mpf(x.mid) for x in (aa,u,A,b,dz)]
    s=(bm+am/(1+um))*dm
    for _ in range(5):
        u1=um*mp.exp(-s); l=mp.log1p(bm*um*(-mp.expm1(-s))/(Am+bm*u1)); s-=(s+am/bm*l-Am*dm)/(1+am*u1/(Am+bm*u1))
    def fun(z):return z+aa/b*iv.ln((A+b*u)/(A+b*u*iv.exp(-z)))-A*dz
    delta=mp.mpf('1e-36')
    for _ in range(25):
        sl=I(s-delta);su=I(s+delta)
        if hi(fun(sl))<0<lo(fun(su)):break
        delta*=10
    else:raise RuntimeError('could not enclose attenuation')
    s=I([lo(sl),hi(su)]); J1=J*iv.exp(-s); log=iv.ln((A+b*u)/(A+b*u*iv.exp(-s))); R=aa*ss/b*log; B=J*(1-iv.exp(-s))-R
    return J1,R,B,delta
maxres=mp.mpf(0); maxbr=mp.mpf(0); sumres=I(0); modal=I(0); sumactive=I(0); sumbackground=I(0)
for i in range(N):
 for j in range(N):
    f=weights[i]*weights[j]/area; J=P*f
    for z in range(Nz):
        t=T[i][j][z];J,r,bg,br=step(J,t);maxbr=max(maxbr,br);sumactive+=r*area;sumbackground+=bg*area
        H=I(0); flux=I(0)
        for axis,idx,NN,aa,dist in [(0,i,N,dx*dz,dx),(1,j,N,dx*dz,dx),(2,z,Nz,area,dz)]:
            for sgn in (-1,1):
                if 0<=idx+sgn<NN:
                    ix=[i,j,z];ix[axis]+=sgn;flux+=kap*aa/dist*(T[ix[0]][ix[1]][ix[2]]-t)
                else:H+=aa*(load/surface+G/surface*(Th-t)+eps*sigma*(Th**4-t**4))
        res=flux+H-(g*r-bg)*area
        maxres=max(maxres,absub(res));sumres+=res
    modal+=iv.sqrt(f*J)*area
    if i%6==0 and j==N-1:print('row',i,'maxres',mp.nstr(maxres,12),flush=True)
# rigorous pointwise sensitivity constants on broad band 77..80 K.
Tlo=I('77');Thi=I('80'); pl,ph=pop(Tlo),pop(Thi); ppmin=d/k/Thi**2*pl*(1-ph);ppmax=d/k/Tlo**2*ph*(1-pl); amax=A0*ph; hmax=amax+b
ratio=ppmax/ppmin*(1+ph)**2*iv.exp(hmax*L);theta=L*(g*amax+b)*ratio/g
Ipeak=P*2/(iv.pi*w*w); Imin=Ipeak*iv.exp(-a*a/(w*w)-hmax*L); hmin=A0*ppmin*Imin/((1+Ipeak/Is0)*(1+ph)**2)
lam=g*(1-theta)*hmin;delta=I('0.0001');margin=lam*V*delta
assert hi(theta)<1 and lo(margin)>maxres
assert float(Tc.min())-.0001>77 and float(Tc.max())+.0001<80
beta=sum(weights)**2;D=P-(1-mirror)*modal**2
# At fixed P, |dI_out|/I_out <= A0*p'_max*L*exp(hmax*L)||dT||.
# Derivative of mode power is bounded by P beta^2 times that factor.
Derr=(1-mirror)*P*beta**2*A0*ppmax*L*iv.exp(hmax*L)*delta
assert hi(D+Derr)<20
amp=iv.sqrt(1-mirror)*beta*iv.exp((amax/8-b)*L/2);assert hi(amp)<1
p300=pop(I('300')); h300=A0*p300+b; v=iv.exp(-h300*L/2); kant=(1-mirror)*beta**2*(1+v)**2/(4*v); assert hi(kant)<1
kant_all=(1-mirror)*(1+v)**2/(4*v);assert hi(kant_all)<1
lowT_warm=(1-mirror)*beta*iv.exp(hmax*L/2);assert hi(lowT_warm)<1
mean=sum(T[i][j][z] for i in range(N) for j in range(N) for z in range(Nz))/(N*N*Nz)
meanbox=mean+I([-hi(delta),hi(delta)]);dbox=D+I([-hi(Derr),hi(Derr)])
result=dict(precision_digits=55,N=N,Nz=Nz,temperature_band_K=[77,80],box_radius_K='0.0001',max_cell_residual_W_upper=mp.nstr(mp.ceil(maxres*mp.mpf('1e40'))/mp.mpf('1e40'),26),sum_residual_W=bounds(sumres),max_log_attenuation_halfbracket=mp.nstr(maxbr,8),strict_inward_margin_W=bounds(margin),lambda_W_m3_K=bounds(lam),feedback_theta=bounds(theta),center_mean_K=bounds(mean),certified_discrete_mean_K=bounds(meanbox),center_input_W=bounds(D),certified_input_W=bounds(dbox),frozen_cavity_amplitude_gain_bound=bounds(amp),incident_demand_derivative_subtracted_bound=bounds(kant),all_apertures_bound=bounds(kant_all),low_T_warm_monotonicity_bound=bounds(lowT_warm),active_W=bounds(sumactive),background_W=bounds(sumbackground),status='PASS: strict inward box, unique stationary discrete solution within 77..80 K band, incident power <20 W, fixed-circulation thermal stability; no continuum enclosure')
Path('r03_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
