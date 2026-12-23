"""Exact fraction certificates for continuum frequency envelopes and feedback/noise budgets.
R07 exact endpoints are read from preserved JSON. No continuum mesh accuracy assumed.
"""
from fractions import Fraction as Q
from math import factorial
import json, platform
from pathlib import Path
D=Path(__file__).resolve().parent
f=lambda x:Q(str(x))
c=json.loads((D/'r07_certificate.json').read_text()); E={k:Q(v) for k,v in c['exact'].items()}
pi0,pi1=map(Q,c['pi_interval']); V=2*pi1**2*Q(1,4)*Q(1,20)**2
xi=(f('.8')/f('8.45'))**2; amin=f('.6582119569')*f('.8')/(17*f('8.45')**2); amax=amin*Q(17,11)
B=f('.145')**2; rho=f('.3'); Qm=f('1.05'); dm=f('.95'); dp=f('1.55'); N=32; d=f('.01'); Re=f('1.25'); cross=rho*V/(6*pi0)
# uniform dynamic Hessian remainder coefficient
x=2*rho*Qm
s=sum(Q(max(n-1,(n-1)*(n-2)),factorial(n))*x**(n-2) for n in range(2,9))+2*Q(8*7,factorial(9))*x**7
assert s<1
assert Q(11,115)-(xi+B)*Qm**2-cross*Qm**4>f('.062')
assert xi-cross*Qm**2>f('.0087')
# incident norm via transverse and radial eigenvalues, and solenoidal projection
assert max(Qm**2+Qm/dm+1/dm**2,2/dm**2+2*Qm/dm)/(4*pi0*dm)<f('.5')
assert N*V/4<f('.324')**2
assert N*V/(4*pi0*dm)**2<f('.054')**2
assert f('.062')*36-f('.324')*6>Qm**2*f('.054')**2/(4*f('.0087'))
assert 12*f('.062')>f('.324')
assert (f('.054')+6*B)/xi<21
assert 6**2+21**2<22**2
assert (6+f('.112')*22)**2<75
assert 6*pi1*amax*22**2<7
# norm derivative of A from ball rearrangement, and incident derivative (h' <= delta)
assert Qm*B+Qm**2*V/(4*pi0)+2*xi*Qm+amax<f('.044')
assert N*V*(d/2+(2*Qm+Qm**2*dp)/(4*pi0*dm))**2<f('.22')**2
# near-carrier uniform continuum rate bounds for b (q-dependent rate normalization)
assert (6*(Re+d))**2>=N*(Re+d)**2
rows=[]
for eps in map(f,['.000001','.00001','.0001','.001','.005','.01','.05']):
    ql,qh=1-eps,1+eps; mu=f('.0087')*ql**2
    P=f('1.18')+eps*(f('.22')+f('.044')*f('1.18'))/mu
    dl=6*(Re+d)*eps
    L=ql**3*(max(Q(0),f('4.05')-dl-f('.112')*P))**2
    U=qh**3*(f('4.06')+dl+f('.112')*P)**2
    A=6*pi1*amax*qh*P**2
    rows.append(dict(half_width=float(eps),P_upper=float(P),R_lower=float(L),R_upper=float(U),D_upper=float(A),beta_lower=float(L/(L+A)),beta_exact=str(L/(L+A))))
assert Q(rows[3]['beta_exact'])>f('.9987817')
# Dark angular estimate throughout .95..1.05, R07 same annulus, q^2 factor and exp(2q)<9.
# Verify e^2.1<9 via series plus geometric tail.
t=f('2.1'); assert sum(t**j/factorial(j) for j in range(25))+2*t**25/factorial(25)<9
# R05 proof uses bound 8 on exp(2); q factor replacing 8 by 9 and each polynomial coefficient by Qm^2.
Sd2=E['source_dark_squared']*(Q(9,8)*Qm**2)**2
Pdark2=Sd2/(f('.0087')*dm**2)**2
Fd=2*N*(Qm*Re/2)**N/Q(factorial(N//2)**2)/(1-(Qm*Re/2)**(2*N))*Qm**3
Ld2=Q(3,2)*V*Pdark2*(Qm*rho)**30/Q(factorial(15)**2)*Qm**3
Dark=2*(Fd+Ld2)+6*pi1*amax*Qm*Pdark2
assert Dark<f('2.956e-12')
# All-frequency explicit spectral envelope. For q>=1 R05 material passivity.
K=(2+4/dm+4/dm**2)/(4*pi0*dm)
X=6*pi1*N*V*K*K/amin
assert X<15000 and (6+123)**2<17000 and 123**2>15000
# h(q) <= C/(delta q)^4 using three integrations by parts on u exp(v),
# v=-4.5 u^2 - t, t=(1-u^2)^-1. Use e^-t t^k <= k!.
# bound |f''| by (9+2t^2)^2+9+2t^2+8t^3;
# |f'''| by (9+2t^2)^3+3(9+2t^2)(9+2t^2+8t^3)+24t^3+48t^4.
def add(a,b):
    r=a.copy()
    for k,v in b.items():r[k]=r.get(k,0)+v
    return r
def mul(a,b):
    r={}
    for k,v in a.items():
        for l,w in b.items():r[k+l]=r.get(k+l,0)+v*w
    return r
def sc(a,s):return {k:s*v for k,v in a.items()}
p={0:9,2:2}; r={0:9,2:2,3:8}; F2=add(mul(p,p),r); F3=add(add(mul(mul(p,p),p),sc(mul(p,r),3)),{3:24,4:48}); poly=add(sc(F2,3),F3)
# denominator >=1/1536, via u<=1/4, v>-2 and exp(-2)>1/8.
assert f('4.5')/16+Q(16,15)<2
assert sum(Q(2)**j/factorial(j) for j in range(20))+2*Q(2)**20/factorial(20)<8
H=1536*sum(v*factorial(k) for k,v in poly.items()); assert H>0
# choose integer cutoff with tail bound; exact absolute integrals of simple monomial envelope.
C=Q(17000); Qcut=Q(100000); assert H/(d*Qcut)**4<1
# integral q^3 h^2 <= q^4/4 up to Qcut; above <= H^2/d^8/(4Qcut^4)
low=75*Qm**4/4+7*Qm**2/2
weight=low+C*(Qcut**4-Qm**4)/4+C*H**2/(4*d**8*Qcut**4)
tails=[dict(cutoff=q,upper=float(C*H**2/(4*d**8*Q(q)**4))) for q in (100000,1000000,10000000)]
# Sharper global spectral weight by radial Parseval and interval quadrature.
# Each bin uses exact lower/upper monotonic exponential bounds, rounded outward.
SCALE=10**25
def floor(x):return Q(x*SCALE//1,SCALE)
def ceil(x):return -floor(-x)
def eneg(x):
    # exp(-x) <= reciprocal of positive Taylor polynomial; lower via geometric tail
    S=sum(x**j/factorial(j) for j in range(41))
    hi=ceil(1/S)
    if x>=20:return Q(0),hi
    tail=2*x**41/factorial(41) # all successive ratios < 1/2 for x<20
    return floor(1/(S+tail)),hi
Ilo=Q(0); J0hi=Q(0); J1hi=Q(0)
M=200
for j in range(M):
    l,u=Q(j,M),Q(j+1,M); t0=1/(1-l*l); v0=f('4.5')*l*l+t0
    w0=eneg(v0)[1]; moment=(u**3-l**3)/3
    J0hi+=ceil(moment*w0*w0)
    if u<1:
        t1=1/(1-u*u); w1=eneg(f('4.5')*u*u+t1)[0]
        Ilo+=floor(moment*w1)
        J1hi+=ceil(moment*(9*u+2*u*t1*t1)**2*w0*w0)
    else:
        # |w'|^2 <= (81+36 t^2+4t^4)e^-2t <= (81+72+96)e^-t
        J1hi+=ceil(moment*249*eneg(t0)[1])
assert Ilo>0
# sqrt product upper via AM-GM or outward integer root
from math import isqrt
sqrtprod=Q(isqrt((J0hi*J1hi*SCALE**2).numerator//(J0hi*J1hi*SCALE**2).denominator)+1,SCALE)
parseval=pi1*sqrtprod/(2*d**4*Ilo**2)
parseval4=pi1*J1hi/(2*d**5*Ilo**2)
weight2=low+C*parseval
assert weight2<weight and weight2<f('1.685e14') and parseval4<f('4.337e12')
# band bins are analytic interval weights, not evaluated quadrature of the Maxwell solution
band_weights=[]
for r in rows:
    ep=f(r['half_width']); band_weights.append(dict(half_width=float(ep),bright_integral_lower=2*float(ep)*r['R_lower'],bright_integral_upper=2*float(ep)*(r['R_upper']+r['D_upper'])))
# R07 cycle with scalar instantaneous reciprocal passive feedback; external mode matching t_power per direction.
Rlo,Rhi,Dhi,Ddark=[E[k] for k in ['Rlo','Rhi','Dhi','Ddark']]
miss=Q(3,2)*f('5.85')**2*(Q(2,3)-f('.99')+f('.99')**3/3)
T=Q(1000); g=Q(10000); tp=pi1/(2*g); totalT=T+2+2*tp
expup=Q(3,10**6); assert sum(Q(13)**j/factorial(j) for j in range(35))>1/expup
# floor square root via integer arithmetic
from math import isqrt
def rootlo(x):
    assert x>=0
    den=10**28
    return Q(isqrt(x.numerator*den**2//x.denominator),den)
def cycle(r,trans,nr,dep,eps):
    # feedback rate factor u>= (1-r)/(1+r), <= reciprocal; only matched bright port affected
    v=(1-r)/(1+r); km=v*(Rlo-miss); gamhi=Rhi/v+Dhi+nr+dep
    assert km>13
    port=km/(km+miss+Dhi+nr+dep)
    Delta=213+Rhi*r/(1-r)
    z=(Delta/(2*g))**2; amp=1-z/2-(pi1*z/4)**2/2-gamhi*tp/2
    A=amp**2*(1-(Ddark+nr+dep)*T/2)-expup
    p=port*(1-expup)*A*trans
    a=max(Q(0),p-eps*totalT)
    return a*a,(3+a*a+2*a)/6,a
budgets=[]
for r in map(f,['0','.001','.005','.01','.05']):
  for tr in map(f,['1','.9999','.9995','.999']):
    for nr,dep,eps in [(f('1e-6'),Q(0),Q(0)),(f('5e-7'),f('5e-7'),f('1e-7')),(f('2.5e-7'),f('2.5e-7'),f('1e-7'))]:
      eta, fav, a=cycle(r,tr,nr,dep,eps)
      budgets.append(dict(reflection_amplitude=float(r),transmission_power=float(tr),nr=float(nr),dephasing=float(dep),detuning_norm=float(eps),cycle_lower=float(eta),fidelity_lower=float(fav),cycle_exact=str(eta)))
# select realistic-in-model budget not claimed hardware
sel=next(z for z in budgets if z['reflection_amplitude']==.005 and z['transmission_power']==.9999 and z['dephasing']==2.5e-7)
assert Q(sel['cycle_exact'])>f('.990334') and sel['fidelity_lower']>.996774
# orthogonal final-state branching floor, for declared reference ratio p, rate of loss = (1-p)/p * Gamma0
branch=[]
for b in map(f,['.2','.5','.9','.99','.999','.9999','.999999']):
    gamma=(1-b)/b; ceiling=(Rhi/(Rhi+gamma))**2
    # storage on optical excited manifold, no repumping. exp(-gamma*T) <= 1/(1+gamma*T) (conservative).
    branch.append(dict(branch=float(b),local_loss_over_Gamma0=float(gamma),write_read_upper=float(ceiling),cycle_upper_rational=float(ceiling/(1+gamma*T))))
assert (Rhi/(Rhi+4))**2<f('.664')
# For p=.2, even a perfectly stable auxiliary spin memory needs a port K >= 4sqrt(.99)/(1-sqrt(.99)) to reach .99 write/read.
assert (Q(793)/(Q(793)+4))**2<f('.99')<(Q(795)/(Q(795)+4))**2
# Necessary branch for survival >= .99, using e^x>=1+x.
b_req=T/(T+Q(1,99)); assert b_req>f('.99998')
# Physical conversion for Er:Si site E with assumed 0.2 branch (not vacuum rate equality).
# gamma0 reference proxy b/T1; pulse and time figures are screening only.
life=f('.000365'); proxy=f('.2')/life
physical=dict(lifetime_s=float(life),branch_assumed=.2,desired_rate_proxy_s_inv=float(proxy),storage_s=float(T/proxy),g_over_2pi_Hz=float(g*proxy/(2*pi0)),pulse_s=float(tp/proxy),nr_budget_s_inv=float(f('2.5e-7')*proxy),pure_dephasing_budget_s_inv=float(f('2.5e-7')*proxy),detuning_budget_Hz=float(f('1e-7')*proxy/(2*pi0)))
res=dict(note=__doc__,python=platform.python_version(),uniform_low_q={'q_upper':float(Qm),'P_upper':22,'G_upper':'75 q^3 + 7 q'},band=rows,band_weights=band_weights,dark_band_upper=float(Dark),high_q={'C':17000,'h_constant':H,'cutoff':int(Qcut),'coarse_integral_upper':float(weight),'parseval_integral_upper':float(weight2),'profile_I_lower':float(Ilo),'profile_J0_upper':float(J0hi),'profile_J1_upper':float(J1hi),'parseval_q4_upper':float(parseval4),'tails':tails},feedback=budgets,selected=sel,branching=branch,branch_necessary_survival_99=float(b_req),auxiliary_spin_required_port_interval=[793,795],physical_screen=physical)
(D/'r08_certificate.json').write_text(json.dumps(res,indent=2)); print(json.dumps({k:v for k,v in res.items() if k not in ('feedback','band')},indent=2)); print('band:',[(r['half_width'],r['beta_lower']) for r in rows]); print('PASS')
