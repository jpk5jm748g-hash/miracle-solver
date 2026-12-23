import numpy as np
from scipy.optimize import minimize
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from fractions import Fraction as Q
# vectorized quaternion, use midpoint for candidate only
h=.5; M=40; dt=h/M
x=(np.arange(M)+.5)/M
I=np.eye(2)
X=np.array([[0,1],[1,0]])
Z=np.diag([1,-1])
def f(v):
    knots=np.r_[0,v,0]; us=((1-x)*knots[:-1,None]+x*knots[1:,None]).ravel()
    w=np.ones(2); a=np.zeros((2,3)); z=np.array([0,.6])*dt/2
    for u in us:
        xx=u*dt/2; r=np.sqrt(xx*xx+z*z); c=np.cos(r); s=np.sinc(r/np.pi); b=np.stack([xx*s,z*0,z*s],axis=1)
        w,a=c*w-np.sum(b*a,axis=1), c[:,None]*a+w[:,None]*b+np.cross(b,a)
    return ((1+a[:,0])**2+a[:,1]**2)/4

def E(v):
    k=np.r_[0,v,0]; return h*np.sum(k[:-1]**2+k[:-1]*k[1:]+k[1:]**2)/3
cons=[{'type':'ineq','fun':lambda p: 4.3-E(p[:-1])},{'type':'ineq','fun':lambda p:1-np.abs(np.diff(np.r_[0,p[:-1],0]))},{'type':'ineq','fun':lambda p:f(p[:-1])-p[-1]}]
r=minimize(lambda p:-p[-1],[.9,1.4,1.55,1.4,.9,.85],bounds=[(0,2)]*5+[(0,1)],constraints=cons,method='SLSQP',options={'maxiter':100,'ftol':1e-11})
print(r.success,r.message,r.x,E(r.x[:-1]),f(r.x[:-1])); v=np.floor(r.x[:-1]*10000)/10000;print(v,E(v),f(v),np.diff(np.r_[0,v,0]))
