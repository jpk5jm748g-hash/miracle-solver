import numpy as np
import verify_r8_control as v
N=180;v.N=N;v.dt=20/N
p='results/r13_control_candidate.csv'
x=np.loadtxt(p,delimiter=',',skiprows=1)[1:-1,2]; target=np.array([v.target,.01898]);
for i in range(5):
 y,J=v.eval_states(x,12); print(i,v.field(x)[0],y,flush=True)
 x-=J.T@np.linalg.solve(J@J.T,y-target)
y,J=v.eval_states(x,12); print('final',v.field(x)[0],y,flush=True)
np.savetxt(p,np.c_[np.arange(N+1),np.arange(N+1)*v.dt,np.r_[0,x,0]],delimiter=',',header='node,time,peierls_phase',comments='',fmt=['%d','%.17g','%.17g'])
