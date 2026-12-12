import numpy as np, subprocess, json, csv
N=312; R=5000.; C=2e-9; Rlink=50000.; Rdrv=5.; Rh=500.; t0=1e-6; rise=1e-8
v=0.8+2.5*((np.arange(N)*73)%311)/310
L=np.zeros((N,N)); lines=['Synthetic thermal RC chain, no device-specific data']
for j,x in enumerate(v):
    lines += [f'V{j} d{j} 0 PULSE(0 {x:.15g} 1u 10n 10n 100u 200u)',f'Rs{j} d{j} h{j} {Rdrv}',f'Rh{j} h{j} 0 {Rh}',f'B{j} 0 t{j} I=V(h{j})*V(h{j})/{Rh}',f'Rt{j} t{j} 0 {R}',f'Ct{j} t{j} 0 {C}']
    if j:
        lines.append(f'Rl{j} t{j-1} t{j} {Rlink}')
        L[j,j]+=1; L[j-1,j-1]+=1; L[j,j-1]-=1; L[j-1,j]-=1
lines+=['.options reltol=1e-7 abstol=1e-12 vntol=1e-8','.control','tran 0.2u 80u 0 0.1u','set wr_singlescale','set wr_vecnames','set numdgt=15','wrdata transient.dat '+' '.join(f'v(t{i})' for i in range(N)), 'quit','.endc','.end']
open('bank.cir','w').write('\n'.join(lines)+'\n')
with open('ngspice.log','w') as f: subprocess.run(['ngspice','-b','bank.cir'],stdout=f,stderr=subprocess.STDOUT,check=True)
a=np.loadtxt('transient.dat',skiprows=1)
assert a.shape[1]==N+1 and a.shape[0]>700
K=np.eye(N)+R/Rlink*L
lam,U=np.linalg.eigh(K)
p=v*v*Rh/(Rh+Rdrv)**2
ss=np.linalg.solve(K,R*p)
coeff=U.T@ss
def step(t): return ((1-np.exp(-np.maximum(t,0)[:,None]*lam[None,:]/(R*C)))*coeff[None,:])@U.T
t=a[:,0]; y=a[:,1:]
lo=step(t-t0-rise); hi=step(t-t0)
dev=float(max(np.max(lo-y),np.max(y-hi),0))
conservation=float(np.max(abs(np.sum(y,axis=1)-np.sum(p)*R*(1-np.exp(-np.maximum(t-t0,0)/(R*C)))))) # includes finite rise
assert dev<0.02,(dev,a.shape)
assert np.min(y)>-0.0001 and np.max(y)<R*np.max(p)+0.02
summary=dict(channels=N,samples=int(len(a)),scalar_samples=int(y.size),max_interval_violation_K=dev,peak_K=float(y.max()),full_source_power_W=float(np.sum(v*v/(Rh+Rdrv))),max_steady_K=float(max(ss)),finite_rise_sum_difference_K=conservation,scope='synthetic chain; no PDK or production circuit')
open('summary.json','w').write(json.dumps(summary,indent=2)+'\n')
print('RESULT',json.dumps(summary))
print('PASS: all thermal nodes, all transient samples compared to analytic finite-rise bracket')
