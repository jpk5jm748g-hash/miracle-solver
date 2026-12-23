import numpy as np
from math import pi
rng=np.random.default_rng(106);n=12000
k=np.exp(rng.uniform(np.log(.1),np.log(5),n));u=np.exp(rng.uniform(np.log(1.5),np.log(50),n));dt=.01;dur=rng.integers(20,251,n)*dt;b=rng.uniform(0,.8,n);p0=np.arcsin(b);q=p0+2*pi
p=np.repeat(p0[:,None],3,axis=1);v=p*0
rhos=np.array([.35,.5,.65,.8,1.,1.2,1.4,1.6,1.8]);K=np.zeros((n,len(rhos)));best=(np.inf,None)
B=2*(np.sqrt(1-b*b)-b*np.arccos(b));theta=.001761963069422789
lap=lambda p:np.stack([p[:,0]-p[:,1],2*p[:,1]-p[:,0]-p[:,2],p[:,2]-p[:,1]],axis=1)
def a(p,v,u):
 f=b[:,None]-np.sin(p)-k[:,None]*lap(p)-v;f[:,0]+=u;return 2*f
for j in range(1400):
 t=j*dt;U=u*(t+dt/2<dur)
 p1=v;v1=a(p,v,U);p2=v+dt/2*v1;v2=a(p+dt/2*p1,v+dt/2*v1,U);p3=v+dt/2*v2;v3=a(p+dt/2*p2,v+dt/2*v2,U);p4=v+dt*v3;v4=a(p+dt*p3,v+dt*v3,U)
 p+=dt*(p1+2*p2+2*p3+p4)/6;v+=dt*(v1+2*v2+2*v3+v4)/6
 d0=np.abs((p+pi)%(2*pi)-pi).max(axis=1)
 d=1-np.cos(np.minimum(pi,d0[:,None]+rhos));aa=(np.sqrt(1+.5*d*d)-1)/.5
 K=(K+dt)*np.exp(aa*dt)
 if j%10!=9:continue
 E=.25*np.sum(v*v,axis=1)+np.sum(np.cos(q[:,None])-np.cos(p)-b[:,None]*(p-q[:,None]),axis=1)+k/2*np.sum(np.diff(p,axis=1)**2,axis=1)
 grad=np.sin(p)-b[:,None]+k[:,None]*lap(p)
 norm=np.sqrt(np.sum(grad*grad,axis=1)+.5*np.sum(v*v,axis=1))
 cap=(np.min(p,axis=1)[:,None]-rhos>(pi-p0)[:,None])&(np.max(p,axis=1)[:,None]+rhos<(3*pi-p0)[:,None])&(E[:,None]+norm[:,None]*rhos+rhos*rhos/2<B[:,None])&(t>=dur[:,None])
 ic=1e-4*16*theta*K*(np.log(2)*1.5+12*np.log(10))/(rhos*rhos)
 obj=np.where(cap,ic*k[:,None],np.inf);ind=np.unravel_index(np.argmin(obj),obj.shape);val=obj[ind]
 if val<best[0]:
  i,l=ind;best=(val,dict(k=k[i],u=u[i],dur=dur[i],t=t+dt,rho=rhos[l],K=K[i,l],energy=E[i],L=3.291059784754533e-16/val,ic=val/k[i],b=b[i]));print(best,flush=True)
print('FINAL',best)
