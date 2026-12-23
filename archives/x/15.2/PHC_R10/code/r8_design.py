#!/usr/bin/env python3
"""R8: exact rational passive-stack bound; independent TMM audit; reduced PEC
sensitivity and energy/transport ledger.  Ordinary local arithmetic, not a
specialized electromagnetic or quantum-mechanical solver.  No measured yields.
"""
from fractions import Fraction as F
from math import factorial,isqrt,pi,sqrt,log,asinh,exp
from pathlib import Path
import json, math, sys, platform
import numpy as np
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parents[1]
class I:
    def __init__(self,a,b=None):
        if isinstance(a,I): self.a,self.b=a.a,a.b
        else: self.a,self.b=F(a),F(a if b is None else b)
        assert self.a<=self.b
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

def tmm_exact(t):
    M=[[C(1),C(0)],[C(0),C(1)]]
    for n,d in [(C('2.45'),t),(C('1.9','0.005'),200)]:
        phase=n*C(2*PI*d/lam); cs=phase.cos(); sn=phase.sin(); j=C(0,-1)
        M=matmul(M,[[cs,j*sn/n],[j*sn*n,cs]])
    B=M[0][0]+M[0][1]*nglass; D=M[1][0]+M[1][1]*nglass
    r=(B*nw-D)/(B*nw+D); tr=C(2*nw)/(B*nw+D)
    R=r.norm2(); T=tr.norm2()*nglass/nw; return R,T,1-R-T

def tmm_float(t):
    M=np.eye(2,dtype=complex)
    for n,d in [(2.45,t),(1.9+.005j,200)]:
        u=2*pi*n*d/float(lam); M=M@np.array([[np.cos(u),-1j*np.sin(u)/n],[-1j*n*np.sin(u),np.cos(u)]])
    B,D=M@np.array([1,1.52]); r=(float(nw)*B-D)/(float(nw)*B+D); tr=2*float(nw)/(float(nw)*B+D)
    R,T=abs(r)**2,1.52/float(nw)*abs(tr)**2;return R,T,1-R-T
# photon and Gibbs energy constants are explicit, exact decimal inputs.
h=F('6.62607015e-34'); c=F(299792458); e=F('1.602176634e-19'); NA=F('6.02214076e23'); Far=e*NA
Eph=h*c/(lam*F('1e-9')); Erev=F(237130)/(2*Far); fac=F(237130)/(2*NA*Eph)
P=F('0.001'); area=F('1e-6'); phi=P/Eph; maxI=e*phi; maxmol=phi/(2*NA)*3600
R0,T0,A0=tmm_exact(80)
assert R0.b<1 and R0.a>0 and T0.a>0 and A0.a>0
# Passive excess-polarization bound with lossy planar background allowed.
# Bound max field in water by 1+|r|.  Cylinder volume pi d^2 h/4.
opts=[('A_baseline',20,6,4,80),('C_small_dense',15,6,4,80),('B_optical_candidate',15,9,4,80)]
rows=json.loads((ROOT/'R7_R8/raw/rcwa/rcwa_results.json').read_text())
refinement=ROOT/'R7_R8/raw/rcwa_fine/rcwa_results.json'
if refinement.exists():rows+=json.loads(refinement.read_text())
optdata=[]
for name,p,d,hgt,t in opts:
    R,T,ab=tmm_exact(t); gain=(1+sqrt_up(R.b))**2
    U=min(F(1), (2*PI.b/lam/nw)*material*(PI.b*F(d,2)**2*hgt/F(p*p))*gain)
    UV=min(F(1), (2*PI.b/lam/nw)*material*(PI.b*F(d,2)**2*hgt/F(p*p))*4)
    entries=sorted([x for x in rows if (x['p'],x['d'],x['h'],x['t'])==(p,d,hgt,t)],key=lambda r:(r['nG'],r['nx']))
    unique={x['nG']:x for x in entries}; entries=list(unique.values()); finest=entries[-1]
    assert 0<=finest['Aau']<float(U)
    aa=finest['Aau']; ft=finest['Afto']; r=finest['R']; tt=finest['T']
    upper_scenario=aa*float(fac); A_num=np.array([x['Aau'] for x in entries]); gap=abs(A_num[-1]-A_num[-2])/A_num[-1] if len(entries)>1 else None
    optdata.append(dict(name=name,pitch_nm=p,diameter_nm=d,height_nm=hgt,TiO2_nm=t,Au_count=int(F(10**12,p*p)),area_fraction=pi*d*d/(4*p*p),mass_Au_ug=pi*d*d/4*hgt/p**2*1e12*1e-21*19.32*1e6,background_R=R.dec(),background_T=T.dec(),background_A=A0.dec(),Aau_bound=float(U),Aau_bound_outward=I(0,U).dec(),Aau_bound_simple=float(UV),eta_bound=float(U*fac),eta_bound_outward=I(0,U*fac).dec(),I_upper_uA=float(U*maxI*10**6),H2_upper_umol_h=float(U*maxmol*10**6),nG=finest['nG'],Aau=aa,Afto=ft,R=r,T=tt,closure=finest['closure'],last_relative_change=gap,ideal_chemical_ceiling_at_numeric_A=upper_scenario,I_ceiling_at_numeric_A_uA=float(maxI)*aa*1e6,H2_ceiling_at_numeric_A_umol_h=float(maxmol)*aa*1e6,all_resolutions=entries))
# An independent exact interval reference for blank planar layers.
audit=[]
for t in (40,80,120):
    r,tv,a=tmm_exact(t); rf,tf,af=tmm_float(t)
    ref=next(x for x in rows if x['d']==0 and x['t']==t)
    diff=max(abs(rf-ref['R']),abs(tf-ref['T']),abs(af-ref['Afto']))
    assert diff<1e-12
    audit.append(dict(t=t,R=r.dec(),T=tv.dec(),A=a.dec(),RCWA_max_abs_diff=diff))
# Hypothetical charge/voltage/transport sensitivity. Device inputs are NOT measured.
# jL = optical absorption × photon flux density × independent paired utilization.
# diode voltage falls with j, Butler-Volmer losses rise. Use n=2 only for sensitivity.
kB=1.380649e-23; temp=298.15; Vt=kB*temp/float(e); E0=float(Erev); Ra=.0005/1+.0002
Jideal=float(maxI/area); GH=0.6*1e-6/.0005+1.0*1e-6/.001
DH,DO=4.5e-9,2.0e-9; L=.0005; Fval=float(Far)
scenarios=[]
for opt in optdata:
 for pcol in (0.,.1,.3,1.):
  for j0 in (1e-5,1e-9,1e-12):
   jL=Jideal*opt['Aau']*pcol
   def V(j):return 2*Vt*math.log1p(max(0.,jL-j)/j0)
   def load(j):return E0+2*Vt*(asinh(j/(2*.01))+asinh(j/(2*.1)))+Ra*j
   J=0. if V(0)<=load(0) or jL==0 else brentq(lambda x:V(x)-load(x),0.,jL,xtol=1e-13)
   rate=J*float(area)/(2*Fval); eta=237130*rate/float(P); H=285830*rate
   Pa=float(P)*(opt['Aau']+opt['Afto']); Q=Pa-H
   assert Q>=-1e-12 and J<=jL+1e-12
   assert abs(Pa-H-Q)<1e-14
   scenarios.append(dict(name=opt['name'],paired_utilization_assumed=pcol,diode_J0_A_m2_assumed=j0,ideality_assumed=2,J_L_A_m2=jL,Voc_V=V(0),J_A_m2=J,I_uA=J,eta_G=eta,H2_umol_h=rate*3600*1e6,O2_umol_h=rate*1800*1e6,ohmic_drop_V=Ra*J,heat_uW=Q*1e6,temperature_rise_K=Q/GH,H2_surface_minus_bulk_mol_m3=(J/(2*Fval))*L/DH,O2_surface_minus_bulk_mol_m3=(J/(4*Fval))*L/DO))
# Necessary j0 thresholds (monotone diode model, no load overpotential at j=0).
for opt in optdata:
    opt['diode_J0_critical_p1_n1_A_m2']=Jideal*opt['Aau']/math.expm1(E0/Vt)
    opt['diode_J0_critical_p1_n2_A_m2']=Jideal*opt['Aau']/math.expm1(E0/(2*Vt))
    opt['max_1D_thermal_rise_at_numeric_absorption_K']=float(P)*(opt['Aau']+opt['Afto'])/GH
out=dict(status='Numerical local-reference optics; exact model-conditional material bounds; illustrative PEC parameters, not material calibration',environment=dict(python=sys.version,numpy=np.__version__,platform=platform.platform()),wavelength_nm=float(lam),photon_eV=float(Eph/e),Erev_V=E0,gibbs_factor=float(fac),photon_flux_s=float(phi),ideal_current_uA=float(maxI*10**6),ideal_H2_umol_h=float(maxmol*10**6),all_input_power_temperature_bound_K=float(P)/GH,TMM_audit=audit,designs=optdata,scenarios=scenarios,max_RCWA_closure=max(x['closure'] for x in rows))
(ROOT/'verification/r8_design_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:out[k] for k in ['wavelength_nm','photon_eV','Erev_V','gibbs_factor','ideal_current_uA','ideal_H2_umol_h','all_input_power_temperature_bound_K','TMM_audit','max_RCWA_closure']},indent=2))
for x in optdata:print(x['name'],'Aau=',x['Aau'],'Aau certified <=',x['Aau_bound'],'eta bound=',x['eta_bound'],'eta numeric ideal=',x['ideal_chemical_ceiling_at_numeric_A'],'H2 numeric ideal=',x['H2_ceiling_at_numeric_A_umol_h'],'last rel=',x['last_relative_change'])
print('PASS exact rational bounds, independent planar audit and reduced scenario ledger; actual performance OPEN')
