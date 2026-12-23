"""Postprocess actual ngspice wrdata output. Missing data is a hard failure."""
import numpy as np, json, sys
from pathlib import Path
p=Path(sys.argv[1] if len(sys.argv)>1 else 'jtl_r08_receiver.dat');z=np.loadtxt(p,ndmin=2);assert z.shape[1]==5 and np.isfinite(z).all() and np.all(np.diff(z[:,0])>0)
a=6.62607015e-34/(4*np.pi*1.602176634e-19);H=20*a/68.97e-6;bits=[0,1,0,1,1,0,1,0];t=z[:,0];assert t[0]<.005e-12 and t[-1]>=len(bits)*H-1e-17
rows=[]
for j,b in enumerate(bits):
 lo=j*H;hi=(j+1)*H;mask=(t>lo)&(t<hi);ts=np.r_[lo,t[mask],hi];vs=np.column_stack([np.interp(ts,t,z[:,i]) for i in range(1,5)]);phi=np.sum(np.diff(ts)[:,None]*(vs[1:]+vs[:-1])/2,axis=0)/(2*np.pi*a);rows.append({'bit':b,'ratios':phi.tolist()});assert max(abs(phi-b))<.02
print(json.dumps({'scope':'nominal finite-edge SPICE regression only','rows':rows,'pass':True},indent=2))
