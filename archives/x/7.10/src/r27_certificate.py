"""R27 exact arithmetic certificates, not FEM or material measurements.
Run: python src/r27_certificate.py results/r27_certificate.json
Uses the reference constants independently rechecked in R25/R26.
"""
from fractions import Fraction as F
from math import isqrt, sqrt, pi
from pathlib import Path
import json, sys

def sqrt_interval(x, scale=10**60):
    n=isqrt(x.numerator*scale*scale//x.denominator)
    return F(n,scale),F(n+1,scale)
def atan_interval(x,N):
    s=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(N)),F(0))
    v=s+(-1)**N*x**(2*N+1)/F(2*N+1)
    return min(s,v),max(s,v)
a,b=atan_interval(F(1,5),32);c,d=atan_interval(F(1,239),12)
pl,ph=F('3.141592653589793238462643383279'),F('3.141592653589793238462643383280')
assert pl<16*a-4*d<16*b-4*c<ph
s1,t1=sqrt_interval(F(4289));s2,t2=sqrt_interval(F(39297))
db=[((66-t1)/(67*ph),(66-s1)/(67*pl)),((201-t2)/(138*ph),(201-s2)/(138*pl)),(2/(69*ph),2/(69*pl)),(1/ph,1/pl),((66+s1)/(67*ph),(66+t1)/(67*pl)),((201+s2)/(138*ph),(201+t2)/(138*pl))]
assert all(0<lo<hi<1 for lo,hi in db)
assert db[0][0]>F(1,500)
CG=136172358720;CP=30960;CF=29520
B2=F(136172417760); t=F(1,68086179360)
assert 2/t==CG # t=2/CG
# Exact slope-disjointness threshold at all positive stiffness <=3e-12.
kmax=F(3,10**12); margins=[]
for j in range(5):
    u=db[j][1]; l=db[j+1][0]
    margin=(1-kmax*u/t)*(l-u)-kmax*B2*u
    assert margin>0 and kmax*u<t
    margins.append(str(margin))
k6=F(159,10**13) # 1.59e-11
assert k6*db[-1][1]<t
weak=[]
for k in [F(1,10**14),F(1,10**12)]:
    rows=[]
    for j,(lo,hi) in enumerate(db,1):
        A=t*(1+k*B2)+k*lo
        D=A*A-4*k*lo*t
        _,ds=sqrt_interval(D)
        L=2*k*lo*t/(A+ds); U=k*hi
        assert 0<L<U<t
        rows.append(dict(j=j,lower=str(L),upper=str(U),display=[float(L),float(U)],relative_width=float((U-L)/U)))
    assert all(F(rows[j]['upper'])<F(rows[j+1]['lower']) for j in range(5))
    weak.append(dict(kappa=str(k),intervals=rows))
# R25 endpoint estimates -> individual trace constant.
face_rigid=(1+F(9,2)**2/F(1,40))*12 # 9732
assert face_rigid==9732
Cface=F(3,2)*(2*CF+88*CP*face_rigid+F(CG,2))
assert Cface==141901316640
# Reconstruction and ray-integration constants (proof in R27).
assert 152==9*16+8
C_D=152*16*3*8; C_trace=152*8*3*2; C_energy=152*32*3*8
assert (C_D,C_trace,C_energy)==(58368,7296,116736)
h=F(1,100); kap=F(1); rhoL=F(1)
Dgap=kap/(C_D*rhoL*h)
Cr=4500*((1+F(4,3)*h*h)/kap+2*B2+16*h*h*Cface)
Cb=Cr+1/t
Ct=Cb+rhoL*(C_trace*h*(Cr+2*Cface)+C_energy*h/kap)
gh=1/Ct
assert Dgap==F(25,14592)
assert gh==F(125,11342268329791312527)
# Bound on occupied angular sectors for hard eigenvalues <= 1/100.
N=447214
assert (F(N,2)-F(1,2))**2<=5*10**10<(F(N,2)+F(1,2))**2
traction=N*F(5,9)*F(1,100)
assert traction==F(223607,90)
# Stronger exact and explicit R25 local port, R27 relative band.
g=F(1,68154295059860); q=F(987,1334); beta=F(1,1000); loss=F(1,10**6)
def band(G,e):
    D=(e/G+(beta+beta/(1-beta))/G+beta)/(1-beta)
    eta=1-2*D**2
    L,_=sqrt_interval(eta)
    drop=2*loss/(G*(1-beta)*(1-loss))
    assert L>drop
    return D,eta,(L-drop)**2
G=(q-F(1,2))/2
assert G==F(80,667)
strong_power_gain=10**9*G/(q/2)
assert strong_power_gain==F(320*10**9,987) and strong_power_gain>320000000
D,eta,etal=band(G,F(0));assert eta>F('0.9993733') and etal>F('0.9993399')
xi=F(1,100); up=q+xi*g/t; odd=xi/(1+xi)
sp=(q+up)/2; sm=odd/2; Gexp=(sp-sm)/2; err=max((up-q)/2,odd/2)
explicit_power_gain=10**6*Gexp/(q/2)
assert explicit_power_gain>990000
De,ee,el=band(Gexp,err);assert ee>F('0.9992050') and el>F('0.9991941')
# Rational lower band for exact full finite-thickness assembly (xi=1/2).
G_h=F(1,12);Dh,eh,elh=band(G_h,F(0));assert eh>F('0.9987')
V=pi*pi; vb=pi/48
alpha=float(g)*vb; omega=sqrt(alpha/V); power=float(G)*alpha*omega/2
alphae=float(xi*g)*vb; omegae=sqrt(alphae/V); powere=float(Gexp)*alphae*omegae/2
M=V+pi/4*float(h*rhoL); alphah=vb*float(gh)/2; omegah=sqrt(alphah/M); powerh=float(G_h)*alphah*omegah/2
out={'reference':'Exact bounds inherited from R25/R26, reference R=2, a=1/2, lambda=mu=rho=1.', 'weak_all_six_simple_kappa_max':str(kmax),'adjacent_exact_margins':margins,'six_to_seven_isolation_kappa_max':str(k6),'six_to_seven_gap_lower_at_endpoint':str(t-k6*db[-1][1]),'weak_intervals':weak,'individual_trace_constant':str(Cface),'layer_dirichlet_mass_constant':C_D,'layer_general_trace_constant':C_trace,'layer_general_energy_constant':C_energy,'layer_example':{'h':str(h),'kappa':str(kap),'rho_layer':str(rhoL),'dirichlet_gap':str(Dgap),'assembly_odd_gap_lower':str(gh),'assembly_odd_gap_lower_display':float(gh)},'hard_traction_cluster_upper_below_0p01':str(traction),'hard_traction_multiplicity_bound':'nu <= 5*m*ell/(3*pi), and nu <= 10*ell/(3*pi) for a single conjugate pair of sectors','strong_exact_surface_port':{'gamma_over_alpha_lower':str(G),'power_coefficient_gain_vs_R26_exact_lower':str(strong_power_gain),'band_lossless_lower_exact':str(eta),'band_lossless_lower':float(eta),'passive_lower':float(etal),'normalized_omega':omega,'power_per_amplitude_squared_lower':power},'explicit_surface_port':{'xi':str(xi),'gamma_over_alpha':str(Gexp),'power_coefficient_gain_vs_R26_exact':str(explicit_power_gain),'self_energy_relative_error':str(err),'band_lossless_lower_exact':str(ee),'band_lossless_lower':float(ee),'passive_lower':float(el),'normalized_omega':omegae,'power_per_amplitude_squared':powere},'exact_finite_thickness_assembly_port':{'gamma_over_alpha_lower':str(G_h),'band_lossless_lower':float(eh),'passive_lower':float(elh),'normalized_omega':omegah,'power_per_amplitude_squared_lower':powerh},'scope':'No numerical hard/intermediate stiffness spectral lower intervals, individual traction values, fabricated CAD, material damping or measurements.'}
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path('r27_certificate.json');path.write_text(json.dumps(out,indent=2)+'\n')
print('PASS exact slope, layer and assembled gap, traction, and port arithmetic')
print('all six simple up to',float(kmax),'six-to-seven separated up to',float(k6))
print('layer Dirichlet gap',Dgap,'assembled odd lower',gh,float(gh))
print('strong exact port',float(eta),float(etal),omega,power)
print('explicit port',float(ee),float(el),omegae,powere)
print('assembled exact port',float(eh),float(elh),omegah,powerh)
