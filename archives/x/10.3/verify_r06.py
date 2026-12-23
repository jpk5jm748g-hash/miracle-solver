#!/usr/bin/env python3
"""R06 exact rational certificates. Local symbolic/rational algebra; no device FEM.
The R05 nonlinear comparison is invoked only in its stated normal Markov model.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, sqrt, pi, log, log2
import json, sys, sympy as s
P=Path(__file__).resolve().parent
R=s.Rational; I=s.I; x=s.symbols('x',real=True)
def up(q,scale=10**16):
    q=F(q); assert q>=0
    k=isqrt(q.numerator*scale**2//q.denominator)
    return F(k+int(F(k,scale)**2<q),scale)
def down(q,scale=10**16):
    q=F(q);return F(isqrt(q.numerator*scale**2//q.denominator),scale)
def floor(q,scale=10**8):return F((q*scale).__floor__(),scale)
def ceil(q,scale=10**8):return F((q*scale).__ceil__(),scale)
def interval(q):return {'lower':float(floor(q[0])),'upper':float(ceil(q[1]))}
def atan_bounds(q,N=24):
    z=F(1,q); a=sum(((-1)**k*z**(2*k+1)/F(2*k+1) for k in range(N)),F(0)); b=a+(-1)**N*z**(2*N+1)/F(2*N+1);return min(a,b),max(a,b)
a,b=atan_bounds(5);c,d=atan_bounds(239);pilo=F('3.14159265358979');pihi=F('3.14159265358980');assert pilo<16*a-4*d<=16*b-4*c<pihi
q=json.loads((P/'results_r02.json').read_text()); u=R(q['global_band_external_loading']['u_MHz_exact']);v=R(q['global_band_external_loading']['v_MHz_exact'])
K=s.diag(u+R(1,1000),v+R(1,10),R(1,10000));O=R(5000);G=s.Matrix([[0,0,R(3,20)],[0,0,R(3,2)],[R(3,20),R(3,2),0]])
M=K/2+I*G-I*x*s.eye(3);M6=M.row_join(I*G).col_join((-I*G).row_join(K/2-I*G-I*(2*O+x)*s.eye(3)))
def det(M):return s.Poly(s.interpolate([(j,M.subs(x,j).det(method='domain-ge')) for j in range(M.rows+1)],x),x)
def poly(expr):return s.Poly(s.expand(expr),x)
def sq(p):return poly(p.as_expr()*s.conjugate(p.as_expr()))
def positive(p):
    assert p.LC()>0 and p.eval(0)>0 and p.count_roots(-s.oo,s.oo)==0
D=det(M6);den=sq(D);positive(den)
# H=-sqrt(u*v)*cofactor/determinant. Exact even real response envelope.
cof=lambda row,j:(-1)**(row+j)*det(M6.minor_submatrix(j,row))
C=cof(1,0);assert C==cof(0,1)
Re=poly(-s.re(s.expand(C.as_expr()*s.conjugate(D.as_expr()))))
R0=Re.eval(0)/den.eval(0);assert R0>0
# Choose M0=9.5, so M=9.5*sqrt(uv) < 61 MHz^-2.
M0=R(19,2)
Pden=den*poly(den.as_expr().subs(x,-x)); Pr=Re*poly(den.as_expr().subs(x,-x))+poly(Re.as_expr().subs(x,-x))*den
Pnum=Pr/2-Pden*(R0-M0*x*x);Pnum=poly(Pnum.as_expr() if hasattr(Pnum,'as_expr') else Pnum)
assert Pnum.nth(0)==Pnum.nth(1)==0
positive(Pnum.exquo(poly(x*x)))
H0lo=down(F(u*v))*F(R0);assert H0lo>F('0.99808754') and up(F(u*v))*F(M0)<61
print('R06 all-frequency even real response certificate PASS',flush=True)
# Global vacuum-output occupation spectral density caps for R05 bath assumptions.
nb=R('0.0000062');n_caps={};details={}
for name,row,ext,ncap in [('forward',1,v,R('0.000022')),('reverse',0,u,R('0.000011'))]:
    cfs=[cof(row,j) for j in range(6)]; Q=[sq(c) for c in cfs]
    # only INTERNAL microwave/mechanical normal thermal inputs; all external inputs vacuum.
    # anomalous columns carry 1+n, including vacuum fluctuations.
    N=ext*(nb*(R(1,1000)*Q[0]+R(1,10000)*Q[2])+(K[0,0]+nb*R(1,1000))*Q[3]+K[1,1]*Q[4]+(1+nb)*K[2,2]*Q[5])
    positive(ncap*den-N);n_caps[name]=F(ncap)
    print('R06 global noise cap PASS',name,flush=True)
# Finite input and output mode: sin^2 envelope with identical gate. Parseval variance 1/(3*1e12*T^2).
# Exact lower target fidelity from parity and vacuum+one photon overlap, then R05 triangle bound.
# Verify all candidates using rational roots; choose common gate T=2 ms as in blueprint.
T=F('0.002'); alpha=F('0.99808754')-F(61)/(3*10**12*T*T)
assert alpha>F('0.99808')
rate_lo=2*pilo*10**6; coeff=2*pihi*10**10/F(64170732)
for name,ucap in [('forward',F('0.016')),('reverse',F('0.064'))]:
    n=n_caps[name]; t=2*n
    b=(alpha-up(t*(1+t-alpha*alpha)))/(1+t)
    a=down(1-n); m=min(a,b); assert 0<m<1
    lin=m*m; Plin=up(1-lin)
    N=F('0.000000036'); B=F('1.000013'); Mnorm=up(9*N*B*T)+up(ucap/rate_lo*B)+up(F(8)/rate_lo*N)
    dT=coeff*Mnorm*Mnorm; assert dT<1
    Pnl=2*up(dT)/(1+dT); final=1-(Plin+Pnl)**2
    details[name]={'normal_amplitude_real_lower':float(floor(alpha)),'normal_amplitude_squared_lower':float(floor(alpha*alpha)),'vacuum_output_noise_upper':float(n),'linear_target_fidelity_lower':float(floor(lin)),'nonlinear_D_upper':float(ceil(dT,10**12)),'nonlinear_comparison_purified_distance_upper':float(ceil(Pnl)),'combined_target_fidelity_lower':float(floor(final)), 'exact_combined_fidelity_lower':str(final)}
    assert final>F('0.99')
# Pointwise joint resource optimum for a passive arbitrary graph with positive loss floors,
# port and operator/trace caps. Inverse amplitude is a posynomial in positive U,V,A,B.
# R02 cap example: A,B<=900000; U,V<= R02 external rates/internal loss floors.
U=F('640.003');V=F('640.70732');B=F(900000)
# At fixed U,V, optimum has A/(1+U)=1+B/(1+V), if below A cap.
# Here check which side is stronger; if equality condition outside cap use both caps.
A=min(F(900000),(1+U)*(1+B/(1+V)))
# KKT in log variables: f=sum positive monomials /sqrt(ABUV), sqrt not needed for signs.
# The denominator D=(1+U)(1+V)+A(1+V)+B(1+U).
Den=(1+U)*(1+V)+A*(1+V)+B*(1+U)
Dder={'U':U*(1+V+B),'V':V*(1+U+A),'A':A*(1+V),'B':B*(1+U)}
caps={'U':U,'V':V,'A':F(900000),'B':F(900000)};vals={'U':U,'V':V,'A':A,'B':B}
for k in vals:
    grad=2*Dder[k]-Den
    assert grad<=0 if vals[k]==caps[k] else grad==0
eta_max=4*A*B*U*V/Den**2
# 3-mode fixed frequency attainable at positive internal loss floors, trace caps equal A,B caps times i*gamma/4.
assert F('0.99540756')<=eta_max<F('0.99702302')
print('R06 joint pointwise resource KKT certificate PASS',float(eta_max),flush=True)
# Exact rational log interval arithmetic; use FKG degradable-extension upper bound (Eq. 32).
def ln_unit(x,N=32):
    assert 1<=x<=2
    z=(x-1)/(x+1);z2=z*z;power=z;val=F(0)
    for k in range(N):val+=2*power/(2*k+1);power*=z2
    return val,val+2*power/((2*N+1)*(1-z2))
L2=ln_unit(F(2))
def lg(x):
    assert x>0;k=0
    while x<1:x*=2;k-=1
    while x>2:x/=2;k+=1
    l,u=ln_unit(x);return k+l/L2[1],k+u/L2[0]
def ent(x):
    if not x:return F(0),F(0)
    l,u=lg(1+x);a,b=lg(x);return (1+x)*l-x*b,(1+x)*u-x*a
def cb(t,n0):
    if t<=F(1,2) or n0>=t-F(1,2):return F(0),F(0)
    N=n0/(1-t); gl,gu=ent(N); ll,lu=lg(t/(1-t)); pl,pu=lg(1-t);tl,tu=lg(t)
    e0l,e0u=ent(n0); e1l,e1u=ent(t*N)
    lower=max(F(0),ll-gu)
    upper=max(F(0),min(lu+e0u-e1l,-pl-N*tl-gl,lg((t-n0)/(1-t+n0))[1]))
    assert upper>=lower
    return lower,upper
n=F(1,10)
def front(U):
    A=B=F(900000);h=(U+1)**2/(A*U);t=A*B*U/((U+1+A)*((1+B)*U+1+A+B));return t,h
eta_star_hi=F('0.997023016337');assert ((F(900001)*(1-eta_star_hi)/(1+eta_star_hi))**2)<1800001
best=F(0); bestU=F(1)
for j in range(1001,1301,5):
    t,h=front(F(j));l,_=cb(t,n*h*t)
    if l>best:best=l;bestU=F(j)
# A rectangle dominating all channels in a U interval, including tail U>U*.
def cub(a,b):
    t=front(b)[0] if b<=1341 else eta_star_hi;h=front(a)[1];return cb(t,n*h*t)[1]
stack=[(F(j),F(min(j+20,1341))) for j in range(1,1341,20)]+[(F(1341),F(1342))]
hi=F(0);cells=0;target=F('0.0027')
while stack:
    a,b=stack.pop();bound=cub(a,b);cells+=1
    if bound<=best+target or b-a<=F(1,32) or cells>=5000 or a>=1341:
        hi=max(hi,bound);continue
    m=(a+b)/2;t,h=front(m);l,_=cb(t,n*h*t)
    if l>best:best=l;bestU=m
    stack.extend([(a,m),(m,b)])
assert hi>=best and hi-best<F('0.00636317')
print('R06 FKG improved capacity enclosure',float(best),float(hi),'cells',cells,flush=True)
fixed={}
for name in ['forward','reverse']:
    t=F(q['full_'+name]['eta_lower_exact']);n0=F(q['full_'+name]['noise_upper_exact']);lo,hi0=cb(t,n0);fixed[name]=interval((lo,hi0))
# Exact physical constants and numerical engineering diagnostics; no certification of material or heat link.
hp=6.62607015e-34;kb=1.380649e-23;light=299792458;freq=5e9;tb=.020;nt=6.2e-6;Tmax=hp*freq/(kb*log(1+1/nt));Pabs=q['pump']['internal_loss_W_if_all_absorbed'];
thermal={'max_temperature_K_at_n_6p2e_6':Tmax,'bath_K':tb,'temperature_margin_K':Tmax-tb,'optical_absorption_upper_assumed_W':Pabs,'constant_thermal_link_min_W_per_K':Pabs/(Tmax-tb),'LC_L_H_at_50ohm':50/(2*pi*freq),'LC_C_F_at_50ohm':1/(50*2*pi*freq),'mechanical_Q_target':5e7,'optical_internal_Q_target':light/1550e-9/1e5,'note':'engineering calculations from assigned values, not material certification'}
report={'python':sys.version.split()[0],'sympy':s.__version__,'finite_pulse':{'gate_seconds':float(T),'real_response_center_lower':float(floor(H0lo)),'global_even_curvature_cap_MHz_inv2':61,'forward':details['forward'],'reverse':details['reverse']},'joint_pointwise_resource':{'A':str(A),'B':str(B),'U':str(U),'V':str(V),'eta_exact':str(eta_max),'eta_upper_and_attained':float(eta_max),'lower_witness_band_R02':q['global_band_external_loading']['eta_lower'],'scope':'pointwise passive, loss floors, port norm caps, operator or trace coupling caps; not arbitrary finite-band attainment'},'capacity':{'mediator_only_global':interval((best,hi)),'cells':cells,'best_U':str(bestU),'fixed_reference_channels':fixed,'scope':'regularized unassisted memoryless channel bracket; not exact thermal capacity'},'thermal_and_LC':thermal}
(P/'results_r06.json').write_text(json.dumps(report,indent=2)+'\n'); print(json.dumps(report,indent=2))
