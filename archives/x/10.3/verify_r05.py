#!/usr/bin/env python3
"""R05: exact rational moment, global polynomial and scalar resource certificates.
This is local algebra, not a FEM run or a microscopic device measurement."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, sqrt, log2, pi, exp
import json, sys, math
import sympy as s
P=Path(__file__).resolve().parent
# Machin formula with alternating-series rational remainders verifies pi bounds.
def atan_bounds(q,terms=24):
    x=F(1,q); val=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(terms)),F(0))
    nxt=(-1)**terms*x**(2*terms+1)/F(2*terms+1)
    return min(val,val+nxt),max(val,val+nxt)
a0,a1=atan_bounds(5);b0,b1=atan_bounds(239)
assert F('3.14159265358979')<16*a0-4*b1<=16*a1-4*b0<F('3.14159265358980')
r=json.loads((P/'results_r02.json').read_text()); R=s.Rational; I=s.I
u=R(r['global_band_external_loading']['u_MHz_exact']); v=R(r['global_band_external_loading']['v_MHz_exact']); K=s.diag(u+R(1,1000),v+R(1,10),R(1,10000)); O=R(5000)
G=s.Matrix([[0,0,R(3,20)],[0,0,R(3,2)],[R(3,20),R(3,2),0]])
A=(-K/2).row_join(O*s.eye(3)).col_join((-(O*s.eye(3)+2*G)).row_join(-K/2))
nb=R('0.0000062'); D0=K/2+s.diag(R(1,1000)*nb,0,R(1,10000)*nb); D=s.diag(D0,D0)
assert O**2>4*(G[0,2]**2+G[1,2]**2)
AA=s.kronecker_product(A,s.eye(6))+s.kronecker_product(s.eye(6),A)
V=s.Matrix(6,6,list(AA.inv()*(-D).reshape(36,1)))
assert A*V+V*A.T+D==s.zeros(6) and V==V.T
na=(V[1,1]+V[4,4]-1)/2; vb=2*V[2,2]
assert 0<=na<R('0.000000036') and 0<vb<R('1.000013')
print('R05 exact Lyapunov PASS',flush=True)
# Continuous, all-real-frequency H-infinity norm bounds, not a frequency grid.
x=s.symbols('x',real=True); M=K/2+I*G-I*x*s.eye(3); M6=M.row_join(I*G).col_join((-I*G).row_join(K/2-I*G-I*(2*O+x)*s.eye(3)))
def det(M):return s.Poly(s.interpolate([(j,M.subs(x,j).det(method='domain-ge')) for j in range(M.rows+1)],x),x)
def sq(p):return s.Poly(s.expand(p.as_expr()*s.conjugate(p.as_expr())),x)
den0=det(M6); den=sq(den0)
def sqrt_up(q,scale=10**15):
    k=isqrt(q.numerator*scale**2//q.denominator); k+=int(F(k,scale)**2<q); return F(k,scale)
def assert_positive(p):
    assert p.LC()>0 and p.eval(0)>0
    assert p.count_roots(-s.oo,s.oo)==0
assert_positive(den)
results={}
for name,j,ext,ucap in [('forward',0,u,R('0.016')),('reverse',1,v,R('0.064'))]:
    cofs={i:(-1)**(i+j)*det(M6.minor_submatrix(j,i)) for i in [1,2,5]}
    assert_positive(ucap*den-ext*sq(cofs[1])); assert_positive(8*den-ext*sq(cofs[2]+cofs[5]))
    # Gaussian Wick bound and commutator estimate, with exact pi lower/upper.
    # n_a <= 3.6e-8, V_b <= 1.000013. T=22 ms.
    N=F('0.000000036'); B=F('1.000013'); T=F('0.022'); rate_lo=2*F('3.14159265358979')*10**6
    U=F(str(ucap))/rate_lo; W=F(8)/rate_lo
    Mnorm=sqrt_up(9*N*B*T)+sqrt_up(U*B)+sqrt_up(W*N)
    # g^2/kappa_p = 2*pi*(100 kHz)^2/(64.170732 MHz)
    coeff=2*F('3.14159265358980')*10**10/F(64170732)
    d=coeff*Mnorm**2
    assert d<1
    p=2*sqrt_up(d)/(1+d); fid=((1-d)/(1+d))**2
    assert p<F('0.02')
    results[name]={'all_frequency_optical_response_squared_cap_MHz_unit':float(ucap),'all_frequency_mechanical_quadrature_response_squared_cap_MHz_unit':8,'D_upper':float(d),'D_exact':str(d),'purified_distance_upper':float(p),'squared_fidelity_lower':float(fid)}
    print('R05 all-frequency Sturm certificate PASS',name,flush=True)
# Exact mediator-noise/efficiency frontier at rational external loading ratio U>=1.
AA0=BB0=F(900000); n=F(1,10)
def frontier(U):
    a,b=AA0,BB0
    h=(U+1)**2/(a*U)
    eta=a*b*U/((U+1+a)*((1+b)*U+1+a+b))
    V=1+b*(U+1)/(U+1+a)
    assert eta==4*a*b*U*V/(U*V+(1+b)*U+(1+a)*V+1+a+b)**2
    return eta,h
rows=[]
for U in [1,10,100,300,500,900,1200,1341]:
    eta,h=frontier(F(U)); rows.append({'source_loading_ratio':U,'eta':float(eta),'mediator_noise_per_input_photon':float(n*h),'output_noise':float(n*h*eta)})
# Rational log intervals (atanh series), enclose global capacity optimum for the
# mediator-only thermal-noise example. No exact general channel capacity asserted.
def ln_unit(x,N=24):
    assert 1<=x<=2
    z=(x-1)/(x+1); z2=z*z; power=z; val=F(0)
    for k in range(N): val+=2*power/(2*k+1); power*=z2
    return val,val+2*power/((2*N+1)*(1-z2))
L2=ln_unit(F(2))
def lg(x):
    k=0
    while x<1:x*=2;k-=1
    while x>2:x/=2;k+=1
    l,u=ln_unit(x); return k+l/L2[1],k+u/L2[0]
def ent(x):
    if not x:return F(0),F(0)
    l,u=lg(1+x); a,b=lg(x); return (1+x)*l-x*b,(1+x)*u-x*a
def bounds(t,h):
    N=n*h*t/(1-t)
    if N>=t/(1-t):return F(0),F(0)
    gl,gu=ent(N); l,u=lg(t/(1-t)); pl,pu=lg(1-t); tl,tu=lg(t)
    return max(F(0),l-gu),max(F(0),-pl-N*tl-gl)
# U* = sqrt(1800001), bracketed by 1341 and 1342. eta increasing up to U*.
assert 1341**2<1800001<1342**2
eta_star_hi=F('0.997023017')
# Exact bound eta_star=(A+1-sqrt(1+2A))/(A+1+sqrt(1+2A)) for A=B.
assert ((AA0+1)*(1-eta_star_hi)/(1+eta_star_hi))**2<1800001
# Adaptive interval upper enclosure; use a coarse partition then bisect only
# intervals which could improve global optimum by more than the stopping width.
lo_best=F(0); best_U=None
for j in range(1,1342,20):
    t,h=frontier(F(j)); L,_=bounds(t,h)
    if L>lo_best:lo_best=L;best_U=F(j)
t,h=frontier(F(1341)); L,_=bounds(t,h)
if L>lo_best:lo_best=L;best_U=F(1341)
def ub(a,b):
    t=frontier(b)[0] if b<=1341 else eta_star_hi
    return bounds(t,frontier(a)[1])[1]
# For interval [1341,1342] use eta* cap, also covers all U>U* by dominance.
stack=[(F(j),F(min(j+20,1341))) for j in range(1,1341,20)]+[(F(1341),F(1342))]
upper=F(0); count=0; threshold=F('0.0065')
# fixed tolerance cap on refinement count, still valid if unresolved cells kept.
while stack:
    a,b=stack.pop(); Bnd=ub(a,b); count+=1
    if Bnd<=lo_best+threshold or b-a<=F(1,16) or count>=1600 or a>=1341:
        upper=max(upper,Bnd); continue
    m=(a+b)/2; t,h=frontier(m); L,_=bounds(t,h)
    if L>lo_best:lo_best=L;best_U=m
    stack.extend([(a,m),(m,b)])
assert upper>=lo_best
scale=10**8
L_out=F((lo_best*scale).__floor__(),scale); U_out=F((upper*scale).__ceil__(),scale)
print('R05 frontier capacity bracket',float(L_out),float(U_out),'cells',count,'best U',str(best_U),flush=True)
# Ring and doublet nominal numbers (engineering illustrations, not measurements).
c=299792458.; fsr=5e9; ng=4.; length=c/(ng*fsr); radius=length/(2*pi)
r4=json.loads((P/'results_r04.json').read_text())['oblique_reference_nominal']; target_V=r4['cell_area_m2']*r4['Lz_for_100kHz_m']; area=target_V/length
out={'python':sys.version.split()[0],'sympy':s.__version__,'model':'stationary full-linear local-Markov background; finite 0/1 external signal pulse; optical sum-frequency terms excluded','gaussian_moments':{'optical_vacuum_background_occupation':float(na),'mechanical_position_quadrature_variance':float(vb),'n_a_upper_exact':'0.000000036','V_b_upper_exact':'1.000013'},'nonRWA_nonlinear_error':results,'passive_noise_frontier':rows,'mediator_only_capacity_optimum':{'A':900000,'B':900000,'n_m':0.1,'unassisted_qubits_per_mode_enclosure':[float(L_out),float(U_out)],'best_lower_witness_U':str(best_U),'verified_intervals':count,'scope':'pointwise passive network optimum bracket, not general exact capacity; other baths vacuum'},'log_band_converse_nominal':[{'bandwidth_Hz':b,'eta_upper':r['center_global']['eta']*(1-exp(-2*pi*float(u)*1e6/b))} for b in [10000,1000000,10000000]],'finite_device_nominal':{'uniform_ring_radius_m':radius,'uniform_ring_length_m':length,'same_reference_target_volume_m3':target_V,'same_reference_required_area_m2':area,'untrimmed_site_detuning_cap_Hz_for_5kHz_split_error':sqrt(2*fsr*5000+5000**2),'doublet_retuned_site_detuning_cap_Hz_for_g3_100kHz_with_210kHz_differential':fsr*sqrt(1-(200/210)**2)}}
(P/'results_r05.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
