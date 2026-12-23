import numpy as np
from scipy.integrate import solve_ivp
D=np.diag([1,2,2,1])-np.eye(4,k=1)-np.eye(4,k=-1)
for k in [1.84,1.2,2.4,3.0,.8]:
 p0=np.arcsin(.014)
 for dur in [.48,.6,.8,1.0]:
  for u in [38.22,45,50,55,60,65]:
   def fun(t,z,U):
    p,v=z[:4],z[4:];return np.r_[v,2*(.014+np.array([U,0,0,0])-v-np.sin(p)-k*D@p)]
   a=solve_ivp(lambda t,z:fun(t,z,u),(0,dur),np.r_[np.full(4,p0),np.zeros(4)],rtol=1e-8,atol=1e-10,dense_output=True);b=solve_ivp(lambda t,z:fun(t,z,0),(dur,20),a.y[:,-1],rtol=1e-8,atol=1e-10,dense_output=True)
   err=np.max(abs(b.y[:4,-1]-p0-2*np.pi));
   if err<1e-4:
    ts=np.arange(0,20,.005);z=np.concatenate([a.sol(ts[ts<dur]),b.sol(ts[ts>=dur])],axis=1);rad=np.maximum(.3,1.2*np.exp(-.15*np.maximum(0,ts-5)));w=np.diag(np.linalg.inv(1.5*np.eye(4)+k*D));d=np.minimum(np.pi,abs((z[:4]+np.pi)%(2*np.pi)-np.pi)+np.sqrt(w)[:,None]*rad);rate=-2+1.155*(2-np.cos(d).min(axis=0));A=np.cumsum(rate*.005);B=np.cumsum(np.exp(-A)*.005);th=1.380649e-23*4.2/(3.291059784754533e-16*.0017);g=8*th;W=1.5*g;rat=[]
    for i in range(49,len(ts),50):
     s=np.arange(1,51)/50; amax=A[max(0,i-49):i+1].max();scale=1+s*g*B[i]/W;lp=s*np.log(80)+2*np.log(scale)-s*rad[i]**2*np.exp(-amax)/(W*scale);rat.append(np.exp(min(0,lp.min())))
    print(k,dur,u,err,'fail',sum(rat),'peak',np.max(abs(z[4:])),flush=True)
