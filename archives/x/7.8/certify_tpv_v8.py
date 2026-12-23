#!/usr/bin/env python3
"""All-domain (in the stipulated causal electrostatic material model) interval TPV.
Positive continuum oscillator measure with exact compact absorption band; no real InAs optical fit.
The only frequency support of receiving loss is Eg<E<Eb. Includes certified evanescent k tail.
Requires IEEE-754 RN binary64 +,-,*,/ and mpmath.iv exp/log. Display bounds rounded outward.
"""
import numpy as np, json, math
from pathlib import Path
from scipy.optimize import brentq
from mpmath import iv
from certify_qs_v4 import D,U,pair,add,sub,neg,mul,sq,posdiv
iv.dps=40; I=lambda s:iv.mpf(str(s)); ROOT=Path(__file__).resolve().parent
Eg=I('.35'); Eb=I('.75'); S=I('.5'); epsb=I('12.3201'); epsh=I(4); d=I('2e-8'); Eunit=I('1.602176634e-19'); kbe=I('1.380649e-23')/Eunit; h=I('6.62607015e-34'); TH=1000; TC=300; J0=I('10'); nide=I(2); aux=I(500); bypass=I(10000)
C=Eunit**2/(8*iv.pi*h*d*d)
ONE=(1.,1.); ZERO=(0.,0.); TWO=(2.,2.); FOUR=(4.,4.)

def div(a,b):
    assert np.all(b[0]>0)
    return mul(a,(D(1./b[1]),U(1./b[0])))
def inter(a,b):return float(a),float(b)
def interval_pair(x):return iv.mpf([float(x[0]),float(x[1])])
def weighted_sum(a,b):
    # directed products and conservative bound for reduction in any order. Includes subnormal absolute error.
    v=mul(a,b);N=np.size(v[0]); eps=(N+8)*np.finfo(float).eps
    # General signed sums: use absolute mass envelope, including underflow allowance.
    m=float(np.sum(np.maximum(np.abs(v[0]),np.abs(v[1]))))/(1-eps)
    err=U(m*eps+(N+8)*np.nextafter(0.,1.))
    return D(float(np.sum(v[0]))-err),U(float(np.sum(v[1]))+err)

def setup(ne,nu):
    # All interior float boundaries are used as exact binary64 values. Exact endpoints via iv.
    x=np.linspace(.35000001,.74999999,ne+1); xs=[Eg]+[iv.mpf(float(t)) for t in x]+[Eb]
    el=np.array([pair(t)[0] for t in xs[:-1]]); eu=np.array([pair(t)[1] for t in xs[1:]])
    de=np.array([pair(b-a) for a,b in zip(xs[:-1],xs[1:])]); x=(x[:-1],x[1:]);
    # continuum Lorentz oscillator measure: real part decreases monotonically through absorption band.
    def er(z):return epsb+S*iv.log((Eb**2-z*z)/(z*z-Eg**2))
    re=(np.array([pair(er(t))[0] for t in xs[2:-1]]),np.array([pair(er(t))[1] for t in xs[1:-2]]))
    assert len(re[0])==ne
    a=add(re,ONE); b=pair(iv.pi*S); den=add(sq(a),sq(b)); r2=(sub(ONE,div(mul(TWO,a),den)),posdiv(mul(TWO,b),den));
    u=np.linspace(0,24,nu+1); iu=[iv.mpf(float(t)) for t in u]; ex=np.array([pair(iv.exp(-t)) for t in iu]); v=(ex[1:,0][None,:],ex[:-1,1][None,:]);
    w=np.array([pair((b*b-a*a)/2) for a,b in zip(iu[:-1],iu[1:])]);
    return xs,(el,eu),(de[:,0],de[:,1]),x,r2,v,(w[:,0][None,:],w[:,1][None,:])

def spectrum(data,plasma,gamma):
    xs,E,de,x,r2,v,w=data; p=I(plasma);g=I(gamma); a=2*epsh*p*p/(epsh+1)**2; s=epsh*p*p/(epsh+1); ri=(epsh-1)/(epsh+1)
    R1=ri+a/(g*Eg); R2=1+2/(iv.pi*S);R=R1*R2; assert (R*iv.exp(-24)).b < .5
    tail=16*R*iv.exp(-24)*25; tU=pair(tail)[1];edge=U(288+tU)
    b=sub(pair(s),sq(x)); im=mul(pair(g),x);den=add(sq(b),sq(im)); r1=(add(pair(ri),div(mul(pair(a),b),den)),posdiv(mul(pair(a),im),den))
    rs=(sub(mul(r1[0],r2[0]),mul(r1[1],r2[1])),add(mul(r1[0],r2[1]),mul(r1[1],r2[0])));
    num=mul(FOUR,mul(r1[1],r2[1])); lows=[]; highs=[]
    for i in range(0,len(x[0]),64):
        j=min(i+64,len(x[0])); col=lambda a:(a[0][i:j,None],a[1][i:j,None]);
        n=mul(col(num),v); den=add(sq(sub(ONE,mul(col(rs[0]),v))),sq(mul(col(rs[1]),v))); den=(np.maximum(den[0],n[0]),den[1]);
        # exact tau<=1, even if a rectangle denominator enclosure includes zero.
        l=np.maximum(0,D(np.maximum(0,n[0])/den[1])); u=np.ones_like(l);np.divide(n[1],den[0],out=u,where=den[0]>0);u=np.minimum(1.,U(u));
        z=mul((l,u),w); eps=(z[0].shape[1]+8)*np.finfo(float).eps; tiny=(z[0].shape[1]+8)*np.nextafter(0.,1.)
        lows.extend(np.maximum(0,D((np.sum(z[0],axis=1)-tiny)/(1+eps))));highs.extend(U(U((np.sum(z[1],axis=1)+tiny)/(1-eps))+tU));
    return (np.r_[0.,lows,0.],np.r_[edge,highs,edge]),float(tail.b)

class Opt:
    def __init__(self,data,W):
        self.xs,self.E,self.de,*_=data;self.W=W; self.base=mul(W,self.de);self.wE=mul(self.base,self.E)
        self.hot=self.bose('0',TH); self.midE=(self.E[0]+self.E[1])/2;self.midW=(self.base[0]+self.base[1])/2
    def bose(self,V,T):
        v=I(V); z=np.array([pair(1/(iv.exp((t-v)/(kbe*T))-1)) for t in self.xs]);return z[1:,0],z[:-1,1]
    def at(self,V):
        v=I(V);cold=self.bose(V,TC); diff=sub(self.hot,cold);der=div(mul(cold,add(ONE,cold)),pair(kbe*TC));
        j=I(0)+C*interval_pair(weighted_sum(self.base,diff)); dj=-C*interval_pair(weighted_sum(self.base,der));q=C*interval_pair(weighted_sum(self.wE,diff));
        exp=iv.exp(v/(nide*kbe*TC)); jnr=J0*(exp-1); djnr=J0*exp/(nide*kbe*TC);P=v*(j-jnr)-aux;dP=j-jnr+v*(dj-djnr);
        return P,dP,q,j,jnr
    def estimate(self):
        E=self.midE; W=self.midW;kb=float(kbe.mid);C0=float(C.mid)
        def deriv(v):
            nh=1/np.expm1(E/(kb*TH));nc=1/np.expm1((E-v)/(kb*TC));e=np.exp(v/(2*kb*TC));
            return C0*np.sum(W*(nh-nc-v*nc*(1+nc)/(kb*TC)))-10*(e-1+v*e/(2*kb*TC))
        return brentq(deriv,0,.34)
    def cert(self):
        v=self.estimate();vm=round(v,6); center=self.at(str(vm));
        # For all v in [0,Eg), strict concavity gives the global supporting-line bound.
        # Use the sign of two certified derivatives to tighten the voltage range.
        for w in [.001,.002,.004,.008,.016,.032,.064,.128]:
            l=max(0.,round(vm-w,6));u=min(.349,round(vm+w,6));lo=self.at(str(l));hi=self.at(str(u));
            if lo[1].a>0 and hi[1].b<0:break
        else: raise RuntimeError('failed to bracket optimum')
        assert lo[1].a>0 and hi[1].b<0
        # P<=P(vm)+max{P'(vm)*(l-vm),P'(vm)*(u-vm)}, use interval upper.
        pd=center[1]*iv.mpf([float(l-vm)-1e-15,float(u-vm)+1e-15]);up=center[0].b+max(iv.mpf(0),pd.b)
        # At fixed feasible midpoint: heat and exergy include illustrative bypass; no physical support yet.
        eff=center[0]/(center[2]+bypass);exeff=eff/(1-I(TC)/TH)
        return dict(voltage_bracket_V=[l,u],evaluated_voltage_V=vm,power_W_m2=[pair(center[0])[0],pair(up)[1]],evaluated_power_W_m2=list(pair(center[0])),radiative_heat_W_m2=list(pair(center[2])),efficiency_with_10kW_bypass=list(pair(eff)),exergy_efficiency_with_bypass=list(pair(exeff)),gross_photocurrent_A_m2=list(pair(center[3])),nonradiative_current_A_m2=list(pair(center[4])),derivative_at_bracket=[list(pair(lo[1])),list(pair(hi[1]))])

def run(ne,nu):
    dat=setup(ne,nu);rows=[]
    for p in ['.40','.45','.50']:
      for g in ['.03','.06','.10']:
        W,tail=spectrum(dat,p,g);r=Opt(dat,W).cert();r.update(plasma_eV=p,damping_eV=g,k_tail_dimensionless_upper=tail);rows.append(r); print(json.dumps(r),flush=True)
    best=max(rows,key=lambda r:r['power_W_m2'][0]);up=max(r['power_W_m2'][1] for r in rows)
    return dict(energy_bins=ne+2,k_bins=nu,designs=rows,best_certified_lower_design=[best['plasma_eV'],best['damping_eV']],global_discrete_max_net_power_W_m2=[best['power_W_m2'][0],up],winner_separated=all(r['power_W_m2'][1]<best['power_W_m2'][0] for r in rows if r is not best))
if __name__=='__main__':
    import sys
    n=int(sys.argv[1]) if len(sys.argv)>1 else 512; k=int(sys.argv[2]) if len(sys.argv)>2 else 512
    result=run(n,k)
    out={'scope':'Causal ITO-inspired Drude emitter and exact positive continuum-oscillator absorber, no measured film or actual InAs model; QS p channel, fixed 20 nm, perfect interband carrier collection, voltage-independent optics, illustrative diode leakage and auxiliary/bypass; discrete emitter family only.','parameters':{'Eg_eV':.35,'Eb_eV':.75,'S':.5,'epsb':12.3201,'eps_h':4,'gap_nm':20,'Th_K':TH,'Tc_K':TC,'J0_A_m2':10,'ideality':2,'aux_W_m2':500,'illustrative_bypass_W_m2':10000},**result}
    (ROOT/'tpv_v8_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print('FINAL',json.dumps(out),flush=True)
