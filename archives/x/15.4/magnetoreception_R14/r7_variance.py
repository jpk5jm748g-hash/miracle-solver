"""Pilot-trained conservation controls, independent holdouts, bounded confidence.
Exact rational coefficients rounded to 6 decimals, frozen using R6 pilot only.
"""
import json, numpy as np
from fractions import Fraction as F
from math import sqrt,log,ceil
from pathlib import Path
ks=np.array([1.2,.9]);kt=np.array([.7,1.1]);k=.7;lam=np.array([.8,.3])
def load(name):
 a=np.loadtxt(name,delimiter=',',skiprows=1);S=a[:,[3,7]];T=a[:,[4,8]];n=a[:,[5,9]]
 errs=np.abs(S[:,:,None]/ks+T[:,:,None]/kt-n[:,:,None]/k);states=errs.argmin(axis=2)
 assert np.all(states[:,0]==states[:,1]) and errs.min(axis=2).max()<1e-12
 # Ambiguity check: if state fits both rates within tolerance, reject.
 assert np.min(errs.max(axis=2))>1e-12
 s=states[:,0];d=S[:,1]-S[:,0];flux=(S+T)[:,1]-(S+T)[:,0];m=(n[:,1]-n[:,0])/k
 C=np.array([np.where(s==0,flux+lam[0]*m,-lam[1]*m),np.where(s==1,flux+lam[1]*m,-lam[0]*m)]).T
 return a,d,C
_,d,C=load('r6_full_pilot.csv');coeff=np.round(np.linalg.lstsq(C-C.mean(0),d-d.mean(),rcond=None)[0],6);bf=[F(str(x)) for x in coeff]
# For terminal conformation s, corrected difference is difference of linear function of (p,n), 0<=p<=n<=1.
# Exact max absolute difference = span of values at triangle vertices.
bounds=[]
for s in (0,1):
 a=(F(str(ks[s]))-bf[s]*(F(str(ks[s]))-F(str(kt[s]))))/F(7,10)
 b=(-bf[s]*F(str(kt[s]))-(bf[s]-bf[1-s])*F(str(lam[s])))/F(7,10)
 v=[F(0),b,a+b];bounds.append(max(v)-min(v))
B=max(bounds);out=dict(beta=coeff.tolist(),bound=float(B),bound_exact=[B.numerator,B.denominator],cases={})
for name in ['r6_full_pilot.csv','r6_full_trajectories.csv','r7_fresh.csv']:
 a,d,C=load(name);v=d-C@coeff;N=len(v);sd0=d.std(ddof=1);sd=v.std(ddof=1);alpha=.05
 # Empirical Bernstein, Maurer-Pontil 2009 Thm 4, apply each tail with alpha/2.
 rad=sqrt(2*sd**2*log(4/alpha)/N)+7*(2*float(B))*log(4/alpha)/(3*(N-1))
 # Hoeffding (valid for fixed, independent coefficients and independent exact trajectories).
 rh=float(B)*sqrt(2*log(2/alpha)/N)
 out['cases'][name]=dict(N=N,raw_mean=float(d.mean()),corrected_mean=float(v.mean()),raw_sd=float(sd0),corrected_sd=float(sd),variance_reduction=float(1-(sd/sd0)**2),corrected_SE=float(sd/sqrt(N)),empirical_bernstein_radius=float(rad),hoeffding_radius=float(rh),interval=[max(-1,float(v.mean()-min(rad,rh))),min(1,float(v.mean()+min(rad,rh)))],inference='descriptive training only' if 'pilot' in name else 'individual empirical Bernstein or Hoeffding bound; not post-hoc minimum')
 # min of two 95% intervals is not guaranteed at 95%; retain only empirical Bernstein in output.
 out['cases'][name]['interval']=[max(-1,float(v.mean()-rad)),min(1,float(v.mean()+rad))]
# Robust dependent-readout sample bound using conservative exact contrast lower magnitude.
j=json.load(open('r7_dual.json'));delta=abs(j['contrast'])-j['contrast_radius'];out['dependent_budget']=[dict(bias_fraction=f,events=ceil(2*log(20)/(delta*(1-2*f))**2)) for f in [0,.1,.25,.4]]
Path('r7_variance.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
