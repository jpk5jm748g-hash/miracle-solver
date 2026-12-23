"""Directed interval certificates for baseline model. All decimals exact inputs.
No ODE solver is needed for the endpoint comparison inequalities.
"""
import json
from pathlib import Path
from mpmath import iv
iv.dps=60
I=lambda v:iv.mpf(str(v))
k=I('0.00008617333262145'); d=I('.035'); Ep=I('1.215'); Ef=I('1.24125')
q=I('.999'); e=I('.9'); g=q*e/(1-q*(1-e))*Ef/Ep-1
b=I('.0002'); L=I('.5'); m=I('.001'); Pmax=I(20)
def params(T):
    p=1/(1+iv.exp(d/(k*T)))
    S=I('0.000025')*Ep*I('1.602176634e-19')/(I('1e-24')*I('.001')*(1+p))
    return 2*p,S

def H(T):return I('.001')+I('.00001')*(300-T)+I('.01')*I('5.670374419e-8')*I('.00015')*(300**4-T**4)
def h(P,T):
    a,S=params(T); return L*(a*S*iv.ln(1+P/S)+b*P)
def c(P,T):
    a,S=params(T); return L*(g*a*S*iv.ln(1+P/S)-b*P)
def cmax(T):
    a,S=params(T); p=S*(g*a/b-1)
    assert p.a>0
    return c(p,T)
def lower(P,T):
    # P(x) belongs to [P-h(P),P]; c is concave, so minimum is at an endpoint.
    plo=P-h(P,T); assert plo.a>0
    input_upper=m*P+(1-m)*h(P,T)
    assert input_upper.b<Pmax.a
    cl=c(plo,T);ch=c(P,T)
    return min(cl.a,ch.a)-H(T),input_upper
# Exact endpoint upper and lower; all quantities have rigorous interval enclosure.
Tlo=I('78.1963'); Thi=I('78.1964'); P=I('629.26')
# close to the peak: bound possible looseness due to endpoint spread.
U=cmax(Tlo)-H(Tlo); V,D=lower(P,Thi)
# If requested narrow endpoints insufficient, expand symmetrically using rational decimals.
if not U.b<0 or not V.a>0:
    Tlo=I('78.1960'); Thi=I('78.1970'); U=cmax(Tlo)-H(Tlo); V,D=lower(P,Thi)
assert U.b<0 and V.a>0,(U,V)
res={'baseline_lower_endpoint_K':str(Tlo),'baseline_upper_endpoint_K':str(Thi),'upper_net_at_lower_K_W':str(U),'lower_net_at_upper_K_W':str(V),'feasible_input_upper_W':str(D),'precision_decimal_digits':iv.dps,'meaning':'Any steady isothermal operating point below lower endpoint fails the cooling condition; at upper endpoint a feasible input cools. Continuity implies at least one threshold in the interval. Analytic strict monotonicity above active threshold proves unique crossing for baseline.'}
Path('r02_interval.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
