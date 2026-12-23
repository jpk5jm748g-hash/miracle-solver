"""Interval certification of the unique maximum-power point in the three-state engine."""
import json, math
from pathlib import Path
from mpmath import iv
iv.dps=28; I=iv.mpf
P=Path(__file__).parent
# Rates normalized by 1e12 s^-1, energies in eV; exact kB/e in eV/K.
e=I('1.602176634e-19'); kb=I('1.380649e-23')/e; th=kb*300; Eg=I('.32'); muL=I('-.05')
f=lambda x:1/(1+iv.exp(x/th)); n=lambda T:1/(iv.exp(Eg/(kb*T))-1)
a=f(-muL); b=1-a; B=iv.exp((Eg-muL)/th); uH=n(1000); vH=1+uH

def calculate(ph,guess):
    uC=ph*n(300); vC=ph*(1+n(300)); u=uH+uC; v=vH+vC
    z0=b+u+a+v*(b+a)+a*u; z1=z0+v-a
    # J(V) = (a*u*B - b*v*y)/(z0*B+z1*y), y=exp(V/theta)
    A=a*u*B; C=b*v; D=z0*B; F=z1
    def deriv(V):
        y=iv.exp(V/th); J=(A-C*y)/(D+F*y)
        Jp=-(C*D+F*A)*y/(th*(D+F*y)**2)
        return J+V*Jp
    Vlo=I(f'{guess-1e-6:.10f}'); Vhi=I(f'{guess+1e-6:.10f}'); dl,dh=deriv(Vlo),deriv(Vhi)
    assert dl.a>0 and dh.b<0 and A.a>C.b
    V=I([Vlo.a,Vhi.b]); c=f(Eg-muL-V); d=1-c
    p=[b*d+b*v+u*d,a*d+a*v+c*v,c*b+c*u+a*u]; Z=sum(p); p=[z/Z for z in p]
    Jh=p[1]*uH-p[2]*vH; J=(A-C*iv.exp(V/th))/(D+F*iv.exp(V/th))
    power=e*I('1e12')*V*J; heat=e*I('1e12')*Eg*Jh; eta=power/heat
    assert power.a>0 and heat.a>0
    return dict(phonon_ratio=str(ph),V_interval=str(V),P_W_interval=str(power),eta_interval=str(eta),deriv_low=str(dl),deriv_high=str(dh))
if __name__=='__main__':
    data=json.loads((P/'advance_results.json').read_text())['three_state_device']; rows=[]
    for r in data:
        z=calculate(I(str(r['phonon_rate_ratio'])),r['V']); rows.append(z); print(z,flush=True)
    (P/'engine_certificate.json').write_text(json.dumps({'assumptions':'mpmath.iv outward rounding; analytic strict unimodality on positive-power interval; specified Markov rates only','results':rows},indent=2)+'\n')
