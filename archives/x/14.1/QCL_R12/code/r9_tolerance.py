"""Monotone robust cutoff and first-order loss budgets under independent boxes.
Frequency, index, width and every period's thickness have the same relative bound d.
Metal conductivity is treated separately and worst-cased. This is a design envelope,
not a probability distribution or full-wave error estimate.
"""
import math,json,itertools
from scipy.constants import c,mu_0
from r9_loss import n,f,fmax,wmax,wmin,tmax,lp,L
from r3 import D

def case(d,sigma,eta):
 # 5% cutoff reserve after all perturbations; strict TE10 propagation reserve.
 w=wmax/(1+d)**3;N=math.floor(tmax/(lp*(1+d)**3));t=N*lp
 wlo=wmin/(1-d)**3
 if w<wlo or N<1:return dict(delta=d,sigma=sigma,eta=eta,feasible=False,wmin_um=wlo*1e6,wmax_um=w*1e6)
 def threshold(fa,na):
  wa=w*(1-d);tt=t*(1-d);om=2*math.pi*fa;k=na*om/c;rs=math.sqrt(math.pi*fa*mu_0/sigma)
  return (2*rs*k/(om*mu_0*tt)+4*rs*math.pi**2/(om*mu_0*k*wa**3))/100/(1-eta)
 v=[dict(factor_f=sf,factor_n=sn,gain_cm=threshold(f*sf,n*sn)) for sf,sn in itertools.product([1-d,1+d],repeat=2)]
 return dict(delta=d,sigma=sigma,eta=eta,feasible=True,width_um=w*1e6,N=N,t_um=t*1e6,wmin_um=wlo*1e6,worst_gain_cm=max(r['gain_cm'] for r in v),corners=v,TE20_over_fmax=c/(n*(1+d)*w*(1+d))/(fmax*(1+d)),TE01_over_fmax=c/(2*n*(1+d)*t*(1+d))/(fmax*(1+d)),f_over_TE10=f*(1-d)/(c/(2*n*(1-d)*w*(1-d))))
if __name__=='__main__':
 a=[case(d,sig,.2) for d,sig in itertools.product([0.,.01,.02,.03,.04,.05],[1e7,2e7,4.1e7])];(D/'r9_tolerance.json').write_text(json.dumps(a,indent=2));print(*[r for r in a if r['sigma']==2e7],sep='\n')
