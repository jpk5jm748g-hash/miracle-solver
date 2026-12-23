import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc
A=qmc.Sobol(3,scramble=True,seed=42).random_base2(14)
x=12*A[:,0]**1.8;y=12*A[:,1]**1.8;t=2*A[:,2]-1
xg,yg=np.meshgrid(np.r_[np.linspace(0,5,26),6,8,12,25],np.r_[np.linspace(0,5,26),6,8,12,25]);x=np.r_[x,xg.ravel(),xg.ravel()];y=np.r_[y,yg.ravel(),yg.ravel()];t=np.r_[t,np.ones(xg.size),-np.ones(xg.size)]
s=x*x; v=y*y; w=s+v-2*x*y*t; dot=x*y*t
pot=-1.34027255*(np.exp(-s/2)+np.exp(-v/2))+.001*np.exp(-w/2)
def val(P,S=s,V=v,W=w,DOT=dot,POT=pot):
 p,b,q,r,D,B=P
 def f(z):
  z=z+b; return p/z+q/z**2+r/z**3, -p/z**2-2*q/z**3-3*r/z**4
 c,cp=f(S); e,ep=f(V); d=D/(W+B)**2; dp=-2*d/(W+B)
 return 3*(c+e+d)+2*(S*cp+V*ep+W*dp)-S*c*c-V*e*e-W*d*d-c*e*DOT-d*(c*(S-DOT)+e*(V-DOT))+POT
base=[1.3646,4.2173,6.1056,-18.007,0,4]
print('base',val(base).min(),flush=True)
p=np.r_[base,-.122];bounds=[(.1,3),(.3,20),(0,200),(-600,0),(0,100),(.3,40),(-1,0)]
for it in range(8):
 vv=val(p[:-1]);idx=np.argpartition(vv,200)[:200];idx=np.unique(np.r_[idx,np.arange(len(vv)-2*xg.size,len(vv),24)])
 def cons(P):
  a,b,q,r,D,B,z=P
  return np.r_[val(P[:-1],s[idx],v[idx],w[idx],dot[idx],pot[idx])-z,a*b*b+q*b+r]
 res=minimize(lambda P:-P[-1],p,bounds=bounds,constraints=[{'type':'ineq','fun':cons}],method='SLSQP',options={'maxiter':150,'ftol':1e-9});p=res.x
 print(it,res.success,p,'full min',val(p[:-1]).min(),flush=True)
