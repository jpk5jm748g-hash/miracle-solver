#!/usr/bin/env python3
"""Reduced sine-basis constrained search, not a global certificate."""
import numpy as np
from scipy.optimize import minimize
from scipy.fft import dst
import verify_r8_control as v
N=360; M=140; v.N=N; v.dt=20/N
old=np.loadtxt('results/r15_control_candidate.csv',delimiter=',',skiprows=1)
x0=np.interp(np.arange(1,N)*v.dt,old[:,1],old[:,2]); B=np.sin(np.pi*np.arange(1,N)[:,None]*np.arange(1,M+1)/N)
lam=2*N*np.sin(np.pi*np.arange(1,M+1)/(2*N))**2/v.dt
B=B/np.sqrt(lam); y=np.sqrt(lam)*dst(x0,type=1)[:M]/N
for sub,it in [(3,28),(6,20)]:
    cache=[None,None]
    def get(y):
        if cache[0] is None or not np.array_equal(y,cache[0]):
            a,j=v.eval_states(B@y,sub);cache[:]=[y.copy(),(a,j@B)]
        return cache[1]
    cons=[{'type':'eq','fun':lambda y:get(y)[0][0]-v.target,'jac':lambda y:get(y)[1][0]}, {'type':'ineq','fun':lambda y:.01898-get(y)[0][1],'jac':lambda y:-get(y)[1][1]}]
    print('start',sub,v.field(B@y)[0],get(y)[0],flush=True)
    r=minimize(lambda y:(v.field(B@y)[0],v.field(B@y)[1]@B),y,jac=True,method='SLSQP',constraints=cons,options={'maxiter':it,'ftol':1e-10});y=r.x
    print('result',r.success,r.message,r.nit,v.field(B@y)[0],get(y)[0],flush=True)
x=B@y
for i in range(4):
    a,j=v.eval_states(x,12);print('polish',i,v.field(x)[0],a,flush=True);x-=j.T@np.linalg.solve(j@j.T,a-np.array([v.target,.01898]))
print('final',v.field(x)[0],v.eval_states(x,12)[0],flush=True)
np.savetxt('results/r16_control_candidate.csv',np.c_[np.arange(N+1),np.arange(N+1)*v.dt,np.r_[0,x,0]],delimiter=',',header='node,time,peierls_phase',comments='',fmt=['%d','%.17g','%.17g'])
