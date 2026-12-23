import sys,time,json
sys.path.insert(0,'.')
import numpy as np
from scipy.optimize import minimize
import verify_r8_control as v
from pathlib import Path
N=240;v.N=N;v.dt=20/N
old=np.loadtxt('results/r13_control_candidate.csv',delimiter=',',skiprows=1)
x=np.interp(np.arange(1,N)*v.dt,old[:,1],old[:,2]); cache=[None,None]
for sub,it in [(5,65),(12,40)]:
 def get(x):
  if cache[0] is None or not np.array_equal(x,cache[0]):cache[:]=[x.copy(),v.eval_states(x,sub)]
  return cache[1]
 cache[:]=[None,None]
 cons=[{'type':'eq','fun':lambda x:get(x)[0][0]-v.target,'jac':lambda x:get(x)[1][0]}, {'type':'ineq','fun':lambda x:.01898-get(x)[0][1],'jac':lambda x:-get(x)[1][1]}]
 start=time.time(); print('start',sub,v.field(x)[0],get(x)[0],flush=True)
 count=0
 def cb(z):
  global count
  count+=1
  if count%20==0:print('iter',count,v.field(z)[0],get(z)[0],time.time()-start,flush=True)
 r=minimize(v.field,x,jac=True,method='SLSQP',bounds=[(-np.pi,np.pi)]*(N-1),constraints=cons,callback=cb,options={'maxiter':it,'ftol':1e-10});x=r.x
 print('result',sub,r.success,r.message,r.nit,r.fun,get(x)[0],time.time()-start,flush=True)
 np.savetxt('results/r14_control_candidate.csv',np.c_[np.arange(N+1),np.arange(N+1)*v.dt,np.r_[0,x,0]],delimiter=',',header='node,time,peierls_phase',comments='',fmt=['%d','%.17g','%.17g'])
