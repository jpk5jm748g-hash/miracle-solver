#!/usr/bin/env python3
"""R9 exact rational interval certificates. Model inputs only; no physical material calibration.
R8 interval primitives reproduced unchanged. Python standard library arithmetic.
"""
from fractions import Fraction as F
from math import factorial,isqrt,pi,sqrt,log,asinh,exp
from pathlib import Path
import json, math, sys, platform
ROOT=Path(__file__).resolve().parents[1]
class I:
    def __init__(self,a,b=None):
        if isinstance(a,I): self.a,self.b=a.a,a.b
        else: self.a,self.b=F(a),F(a if b is None else b)
        assert self.a<=self.b
        # Fixed rational grid, outward rounding at each operation; prevents denominator explosion.
        scale=10**40
        self.a=F((self.a*scale).__floor__(),scale)
        self.b=F((self.b*scale).__ceil__(),scale)
    def __add__(self,y):
        y=I(y);return I(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,y):return self+-I(y)
    def __rsub__(self,y):return I(y)+-self
    def __mul__(self,y):
        y=I(y); z=[self.a*y.a,self.a*y.b,self.b*y.a,self.b*y.b]; return I(min(z),max(z))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=I(y);assert not y.a<=0<=y.b;return self*I(1/y.b,1/y.a)
    def __rtruediv__(self,y):return I(y)/self
    def __pow__(self,n):
        assert n>=0 and int(n)==n
        if n==0:return I(1)
        if n%2==0:
            v=[self.a**n,self.b**n]; return I(0 if self.a<=0<=self.b else min(v),max(v))
        return I(self.a**n,self.b**n)
    def absmax(self):return max(abs(self.a),abs(self.b))
    def dec(self,places=12):
        scale=10**places
        lo=(self.a*scale).__floor__(); hi=(self.b*scale).__ceil__()
        return [float(F(lo,scale)),float(F(hi,scale))]
# pi enclosure follows from Machin arctangent alternating series, verified here.
def atan_bound(x,N=28):
    s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(N)),F(0))
    nxt=(-1)**N*x**(2*N+1)/F(2*N+1)
    return I(min(s,s+nxt),max(s,s+nxt))
PI=16*atan_bound(F(1,5))-4*atan_bound(F(1,239)); PI=I(F('3.141592653589793238462643383279'),F('3.141592653589793238462643383280')) if F('3.141592653589793238462643383279')<=PI.a<=PI.b<=F('3.141592653589793238462643383280') else PI
# Exact Taylor intervals; for sinh/cosh use exp majorant tail with ratio < 1.
def trig(x,odd,hyper=False,N=18):
    x=I(x); s=I(0)
    for j in range(N):
        k=2*j+int(odd); s=s+((1 if hyper else (-1)**j)/F(factorial(k)))*x**k
    # first omitted power. Real trig Taylor polynomial through degree k-1.
    k=2*N+int(odd); a=x.absmax(); rem=a**k/F(factorial(k))
    if hyper:
        assert a<F(k+1);rem=rem/(1-a/F(k+1))
    return s+I(-rem,rem)
class C:
    def __init__(self,a,b=0):
        if isinstance(a,C): self.a,self.b=a.a,a.b
        else:self.a,self.b=I(a),I(b)
    def __add__(self,x):
        x=C(x);return C(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __neg__(self):return C(-self.a,-self.b)
    def __sub__(self,x):return self+-C(x)
    def __rsub__(self,x):return C(x)+-self
    def __mul__(self,x):
        x=C(x);return C(self.a*x.a-self.b*x.b,self.a*x.b+self.b*x.a)
    __rmul__=__mul__
    def norm2(self):return self.a**2+self.b**2
    def __truediv__(self,x):
        x=C(x);d=x.norm2();assert d.a>0; q=self*C(x.a,-x.b);return C(q.a/d,q.b/d)
    def __rtruediv__(self,x):return C(x)/self
    def sin(self):
        return C(trig(self.a,True)*trig(self.b,False,True),trig(self.a,False)*trig(self.b,True,True))
    def cos(self):
        return C(trig(self.a,False)*trig(self.b,False,True),-trig(self.a,True)*trig(self.b,True,True))
def sqrt_up(v,scale=10**14):
    assert v>=0; n=isqrt((v*scale**2).__floor__())+1;return F(n,scale)
def matmul(A,B):
    return [[sum((A[i][k]*B[k][j] for k in range(2)),C(0)) for j in range(2)] for i in range(2)]
lam=F('520.9'); nw=F('1.333'); nglass=F('1.52'); epim=F('2.58044'); epre=F('-3.946161'); chi=epre-nw*nw
material=(chi**2+epim**2)/epim

# Helpers: interval complex linear algebra on the two-dimensional incident-port subspace.
def conj(z):
    z=C(z);return C(z.a,-z.b)
def adj(A):return [[conj(x) for x in row] for row in zip(*A)]
def madd(A,B):return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def mscale(s,A):return [[C(s)*x for x in a] for a in A]
def mv(A,v):return [sum((a*b for a,b in zip(row,v)),C(0)) for row in A]
def outer(v):return [[x*conj(y) for y in v] for x in v]
def innerH(x,H,y):return sum((conj(a)*b for a,b in zip(x,mv(H,y))),C(0))
def solve2(M,b):
    (a,c),(d,f)=M;det=a*f-c*d
    assert det.norm2().a>0
    return [(f*b[0]-c*b[1])/det,(a*b[1]-d*b[0])/det]
def rt(t):
    M=[[C(1),C(0)],[C(0),C(1)]]
    for n,d in [(C('2.45'),t),(C('1.9','0.005'),200)]:
        phase=n*C(2*PI*d/lam);cs=phase.cos();sn=phase.sin();j=C(0,-1)
        M=matmul(M,[[cs,j*sn/n],[j*sn*n,cs]])
    B=M[0][0]+M[0][1]*nglass;D=M[1][0]+M[1][1]*nglass
    return (B*nw-D)/(B*nw+D), C(2*nw)/(B*nw+D)
def root_interval(x,scale=10**16):
    x=I(x);assert x.a>=0
    lo=isqrt((x.a*scale**2).__floor__());hi=isqrt((x.b*scale**2).__floor__())+1
    return I(F(lo,scale),F(hi,scale))
def cq(x):return {'re':x.a.dec(14),'im':x.b.dec(14)}
def real_certificate(z):
    assert z.b.a<=0<=z.b.b; return z.a
# Exact SI constants, same nominal standard water-splitting reference as R8.
h=F('6.62607015e-34'); c=F(299792458); e=F('1.602176634e-19'); NA=F('6.02214076e23'); Far=e*NA
Eph=h*c/(lam*F('1e-9')); Erev=F(237130)/(2*Far); fac=F(237130)/(2*NA*Eph)
Irr=F(1000); Jph=e*Irr/Eph; area=F('1e-6'); VT=F('1.380649e-23')*F('298.15')/e
r,t=rt(80); rho=nglass/nw
assert (r.norm2()+t.norm2()*rho).b<1
# e^- and e^+ basis functions on exact cylinder. Inner product includes q.
# The upper bound includes both scattered zeroth-order co-polarized ports.
rows=[]
for name,p,d,hgt in [('A',20,6,4),('C',15,6,4),('B',15,9,4)]:
    k0=2*PI/lam;kh=k0*nw*hgt
    # sinc(kh)*exp(i kh) exact Taylor enclosure, using positive kh.
    sinc=trig(kh,True,N=10)/kh
    m=C(trig(kh,False,N=10)*sinc,trig(kh,True,N=10)*sinc)
    volume_ratio=PI*F(d,2)**2*hgt/F(p*p)
    q=k0/nw*material*volume_ratio
    H=[[C(q),C(q)*m],[C(q)*conj(m),C(q)]]
    assert real_certificate(H[0][0]*H[1][1]-H[0][1]*H[1][0]).a>0
    b=[C(0,1),C(0,1)*r];g1=[conj(r),C(1)];g2=[conj(t),C(0)]
    I2=[[C(1),C(0)],[C(0),C(1)]]
    M=madd(I2,mscale(F(1,4),matmul(madd(outer(g1),mscale(rho,outer(g2))),H)))
    y=solve2(M,b)
    B=real_certificate(innerH(b,H,b));Y=real_certificate(innerH(y,H,y));Z=real_certificate(innerH(b,H,y))
    assert B.a>0 and Y.a>0 and Z.a>0
    U=((root_interval(Y)+root_interval(Z))/2)**2
    old=q*(1+root_interval(r.norm2()))**2
    assert U.b<B.a<old.a and U.b<1
    rows.append(dict(name=name,pitch_nm=p,diameter_nm=d,height_nm=hgt,r8_A_upper=old.dec(),standing_wave_A_upper=B.dec(),two_port_A_upper=U.dec(),two_port_eta_upper=(U*fac).dec(),two_port_eta_upper_percent=(100*U*fac).dec(),two_port_I_uA_upper=(U*Jph*area*10**6).dec(),two_port_H2_umol_h_upper=(U*Jph*area*3600*10**6/(2*Far)).dec(),proof_diagnostics={'b_norm2':B.dec(),'Kinv_b_norm2':Y.dec(),'b_Kinv_b':Z.dec(),'Gram_determinant':real_certificate(H[0][0]*H[1][1]-H[0][1]*H[1][0]).dec()}))
# Diode-model qualification inverse at specified target, not a measured material characteristic.
def exp_pos(x):
    x=I(x);assert x.a>=0
    # Range reduction (nonnegative x): use Taylor remainder at x/2^k <= 1/2.
    k=0
    while x.b>F(1,2):x=x/2;k+=1
    s=I(0);N=24
    for j in range(N+1):s=s+x**j/F(factorial(j))
    tail=x.b**(N+1)/F(factorial(N+1))/(1-x.b/F(N+2))
    return I(s.a,s.b+tail)**(2**k)
# n=2 only for exact illustrative threshold. J0 criterion involves exp(Vload/2VT).
def exp_load(J,ja,jc,ra):
    a=I(J/(2*ja));b=I(J/(2*jc))
    return exp_pos((Erev+ra*J)/(2*VT))*(a+root_interval(1+a*a))*(b+root_interval(1+b*b))
A_B=F('0.03449588166991676');A_C=F('0.017662458072809546');A_A=F('0.010359100789153036')
Jopt=Jph*A_B
assert Jopt>0
ja=F('.01');jc=F('.1');ra=F('.0007');p=F('.3');j0=F('1e-12');fe=F('.9')
# Fixed desired efficiency eta_G; J includes gas-collection/Faradaic fraction fe.
qual=[]
for et in ('0','0.0001','0.0005','0.001','0.005','0.01'):
    eta=F(et);J=eta*Irr/(Erev*fe)
    D=exp_load(J,ja,jc,ra)-1
    required=(J+j0*D)/Jopt
    j0lim=(Jopt*p-J)/D if Jopt*p>J else I(0)
    qual.append(dict(eta_target=float(eta),J_target_A_m2=float(J),p_required_J0_1e_12=required.dec(10),J0_max_at_p03_A_m2=j0lim.dec(24),charge_supply_possible_p03=bool(Jopt*p>J),positive_feasible_p1_with_illustrative_load=bool(required.b<=1)))
# Reversal of optical ranking with unknown usable charge fractions; common monotone load.
ranking={'pB_over_pC_min_for_B':float(A_C/A_B),'pB_over_pA_min_for_B':float(A_A/A_B),'pC_over_pA_min_for_C':float(A_A/A_C)}
# 1D transient diffusion envelope at a constant reservoir boundary.
# Charge flux upper from the exact two-port optical certificate, not RCWA.
U_B=F(str(rows[-1]['two_port_A_upper'][1])); Jmax=Jph*U_B
L=F('0.0005'); D_H=F('4.5e-9'); D_O=F('2e-9'); kw=F('.6'); kg=F(1); Lg=F('.001')
# Units: concentration mol/m^3, one-dimensional heat model with outer fixed temperatures.
transport={'J_upper_A_m2':float(Jmax),'H2_deltaC_upper_mol_m3':float(Jmax*L/(2*Far*D_H)),'O2_deltaC_upper_mol_m3':float(Jmax*L/(4*Far*D_O)),'all_incident_power_temperature_rise_upper_K':float(Irr/(kw/L+kg/Lg)),'diffusion_time_L2_over_D_H2_s':float(L*L/D_H),'diffusion_time_L2_over_D_O2_s':float(L*L/D_O)}
# A specified dissolved-product concentration-increment budget (not a measured saturation limit).
# For 0.1% target, unit cell optical model and FE=0.9, 0.5 mol/m^3 is a design criterion only.
Jt=F('.001')*Irr/(Erev*fe); dc=F('.5')
transport.update({'target_eta_G':.001,'target_J_A_m2':float(Jt),
                  'assumed_deltaC_budget_mol_m3':float(dc),
                  'H2_path_max_mm_at_target':float(2*Far*D_H*dc/Jt*1000),
                  'O2_path_max_mm_at_target':float(4*Far*D_O*dc/Jt*1000),
                  'H2_path_max_um_at_optical_upper':float(2*Far*D_H*dc/Jmax*10**6),
                  'O2_path_max_um_at_optical_upper':float(4*Far*D_O*dc/Jmax*10**6),
                  'proposed_gap_mm':.4,
                  'H2_deltaC_at_target_gap_mol_m3':float(Jt*F('.0004')/(2*Far*D_H)),
                  'O2_deltaC_at_target_gap_mol_m3':float(Jt*F('.0004')/(4*Far*D_O))})
assert transport['H2_deltaC_at_target_gap_mol_m3']<.5 and transport['O2_deltaC_at_target_gap_mol_m3']<.5
# Optical disk count and Au mass: nominal, with integer aperture edge excluded.
fill=PI*F(9,2)**2/225
geometry={'area_fraction_B':fill.dec(),'equivalent_Au_thickness_nm':(4*fill).dec(),'nominal_Au_mass_ng_at_1mm2':(4*fill*F('19.32')).dec(),'active_cell_count_approx':float(F(10**12,225))}
# Recover prior cancellation archive and check original digest (metadata from GitHub).
import hashlib,zipfile
raw=ROOT/'R9/raw/au-anatase-r8-cancelled.zip'
assert hashlib.sha256(raw.read_bytes()).hexdigest()=='a3e8c616438fa575caf208aa4e6ddfaf09dc471e10f1dcc8693538044cee0a7d'
with zipfile.ZipFile(raw) as f:
    assert f.testzip() is None
    clean=f.read('clean.out').decode(errors='replace')
    assert 'convergence has been achieved' not in clean and 'JOB DONE.' not in clean
out={'scope':'Exact arithmetic for stated local scalar optical model and illustrative reduced load/transport model. No material calibration or positive chemical yield.', 'r0':cq(r),'t0':cq(t),'Erev_V':float(Erev),'photon_eV':float(Eph/e),'J_per_unit_absorption_A_m2':float(Jph),'optics':rows,'numerical_reference_B_A':float(A_B),'qualification':qual,'ranking':ranking,'transport':transport,'geometry':geometry,'prior_interface':'cancelled; input structures and unfinished clean slab SCF recovered; no Au SCF output'}
(ROOT/'verification/r9_exact.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2));print('PASS: exact rational intervals; physical device remains unqualified.')
