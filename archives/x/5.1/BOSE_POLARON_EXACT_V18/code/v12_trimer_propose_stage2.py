from pathlib import Path
exec(Path(__file__).with_name('v12_trimer_propose_stage1.py').read_text().split('base=')[0])
# add more tails and optimize accumulated constraints
b=qmc.Sobol(3,scramble=True,seed=2026).random_base2(16)
x=np.r_[x,60*b[:,0]**3];y=np.r_[y,60*b[:,1]**3];t=np.r_[t,2*b[:,2]-1];s=x*x;v=y*y;w=s+v-2*x*y*t;dot=x*y*t;pot=-1.34027255*(np.exp(-s/2)+np.exp(-v/2))+.001*np.exp(-w/2)
p=np.array([.8823,5.1646,14.7215,-38.0523,100.,40.,-.065]);bounds=[(.1,3),(.3,20),(0,200),(-600,0),(0,1000),(.3,150),(-1,0)];idx=np.array([],int)
for it in range(12):
 vv=val(p[:-1],s,v,w,dot,pot);idx=np.unique(np.r_[idx,np.argpartition(vv,75)[:75]])
 def cons(P):
  a,b,q,r,D,B,z=P
  return np.r_[val(P[:-1],s[idx],v[idx],w[idx],dot[idx],pot[idx])-z,a*b*b+q*b+r]
 res=minimize(lambda P:-P[-1],p,bounds=bounds,constraints=[{'type':'ineq','fun':cons}],method='SLSQP',options={'maxiter':150,'ftol':1e-9});p=res.x
 print(it,res.success,p,'full min',val(p[:-1],s,v,w,dot,pot).min(),flush=True)
