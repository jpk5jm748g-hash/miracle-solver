"""Check actual external ngspice data; deliberately fails if waveform absent."""
from pathlib import Path
import json,numpy as np
p=Path(__file__).resolve().parent/'jtl_r07_loaded.dat';z=np.loadtxt(p,ndmin=2)
assert z.shape[1]==4 and np.isfinite(z).all() and np.all(np.diff(z[:,0])>0)
phi0=6.62607015e-34/(2*1.602176634e-19);period=20*phi0/(2*np.pi*.00008);bits=[0,1,0,1,1,0,1,0];out=[]
assert z[0,0]<period*1e-5 and z[-1,0]>=len(bits)*period*(1-1e-9)
for j,b in enumerate(bits):
 l=j*period;h=(j+1)*period;ts=np.r_[l,z[(z[:,0]>l)&(z[:,0]<h),0],h];rat=[float(np.trapezoid(np.interp(ts,z[:,0],z[:,i]),ts)/phi0) for i in range(1,4)];out.append(rat);assert max(abs(x-b) for x in rat)<.02,(j,rat)
print(json.dumps({'status':'PASS','bits':bits,'flux_ratios':out,'samples':len(z),'scope':'nominal finite-edge circuit only'},indent=2))
