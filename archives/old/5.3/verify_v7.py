"""V7 numerical illustrations; no floating-point result is an analytic certificate."""
import csv, json, math, platform
import numpy as np
import scipy
from scipy.special import j1
from scipy.integrate import solve_ivp

L=2*np.pi; V=L**3; radius=1.; kappa=1.; rho=1.; length=2*np.pi*radius
C=kappa*kappa*length/(4*np.pi*V)
maxK=512
xy=np.arange(-maxK,maxK+1,dtype=np.int64)
q=xy[:,None]**2+xy[None,:]**2
mask=q<=maxK**2
q=q[mask]
xyweights=np.bincount(q,weights=(2*np.pi*radius*kappa/V*j1(radius*np.sqrt(q)))**2,minlength=maxK**2+1)
shell=np.zeros_like(xyweights)
for z in range(maxK+1):
    dz=z*z
    shell[dz:]+=(1 if z==0 else 2)*xyweights[:len(shell)-dz]
energy=np.zeros_like(shell); energy[1:]=rho*shell[1:]/(2*np.arange(1,len(shell)))
M=np.cumsum(shell); E=np.cumsum(energy)
rows=[]
for K in [8,16,32,64,128,256]:
    rows.append({'K':K,'cumulative_ratio':M[K*K]/(C*K*K),'octave_ratio':(E[(2*K)**2]-E[K*K])/(rho*C*np.log(2)), 'octave_energy':E[(2*K)**2]-E[K*K]})
with open('ring_spectrum_v7.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print('Ring C',C); print(*rows,sep='\n')
# Three-mode exact resonance, balanced initial unit inputs, A=B=x and p=-iy.
# x'=-C*x*y, y'=C*x^2. Normalize time s=C*t.
sol=solve_ivp(lambda t,y: [-y[0]*y[1],y[0]**2],[0,5],[1.,0.],rtol=1e-11,atol=1e-13,dense_output=True)
s=np.linspace(0,5,1001); x,y=sol.sol(s)
triad={'max_x_error':float(np.max(np.abs(x-1/np.cosh(s)))),'max_y_error':float(np.max(np.abs(y-np.tanh(s)))),'max_invariant_error':float(np.max(np.abs(x*x+y*y-1))), 'C_lower':.02609516,'C_upper':.03932287}
for p in [.9,.99,.999]:
    a=math.atanh(math.sqrt(p));triad[f'time_times_amplitude_{p}']=[a/triad['C_upper'],a/triad['C_lower']]
print('Triad',triad)
with open('results_v7.json','w') as f: json.dump({'ring_coefficient':C,'ring':rows,'triad':triad,'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},f,indent=2)
# Plot for manuscript.
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(6.0,3.3),layout='constrained')
ax.semilogx([r['K'] for r in rows],[r['cumulative_ratio'] for r in rows],'o-',base=2,label=r'$M(K)/(C K^2)$')
ax.semilogx([r['K'] for r in rows],[r['octave_ratio'] for r in rows],'s--',base=2,label=r'$E(K,2K]/(\rho C\log2)$')
ax.axhline(1,color='black',linewidth=.8,linestyle=':');ax.set_xlabel('Dimensionless cutoff $K$');ax.set_ylabel('Normalized spectral quantity');ax.legend();ax.grid(alpha=.2)
fig.savefig('ring_spectrum_v7.pdf');plt.close(fig)
