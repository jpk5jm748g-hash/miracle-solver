# Same algorithm, parameters, batch size and seed as successful Deepnote block.
import numpy as np, mpmath as mp, scipy, sys, json, pathlib, time
from scipy.stats import beta as betadist
mp.mp.dps=70
m=mp.mpf; h=m('0.005'); H=m(17); lam=m(2); a=m('6.62607015e-34')/(4*mp.pi*m('1.602176634e-19'))
theta=m('1.380649e-23')*m('4.2')/(a*m('0.0001')); sig2=8*theta
E=mp.exp(-lam*h); A=(1-E)/lam; B=h-A; C=h*h/2-h/lam+A/lam
J=(1-E*E)/(2*lam)
vv=sig2*J; pp=sig2/lam**2*(h-2*A+J); pv=sig2/lam*(A-J)
sp=mp.sqrt(pp); c=pv/sp; sv=mp.sqrt(vv-c*c)
dt=float(h); E,A,B,C,sp,c,sv=map(float,(E,A,B,C,sp,c,sv))
p0=np.arcsin(.55); q=p0+2*np.pi; barrier=2*(np.sqrt(1-.55**2)-.55*np.arccos(.55))
N=32768; batch=2048; seed=2026112905; rng=np.random.default_rng(seed)
def lap(z): return np.stack([z[:,0]-z[:,1],2*z[:,1]-z[:,0]-z[:,2],z[:,2]-z[:,1]],axis=1)
fail=guard=joint=0; maxp=maxv=0.; start=time.perf_counter()
for b in range(N//batch):
    p=np.full((batch,3),p0); v=np.zeros_like(p); bad=np.zeros(batch,dtype=bool)
    for j in range(3400):
        F=.55-np.sin(p)-.4*lap(p); F[:,0]+=2.3 if j<400 else 0
        G=-np.cos(p)*v-.4*lap(v)
        z=rng.standard_normal((2,batch,3))
        p,v=p+A*v+B*F+C*G+sp*z[0],E*v+(1-E)*F+B*G+c*z[0]+sv*z[1]
        bad|=(np.max(np.abs(p),axis=1)>8.5)|(np.max(np.abs(v),axis=1)>3.5)
    e=.25*np.sum(v*v,axis=1)+np.sum(np.cos(q)-np.cos(p)-.55*(p-q),axis=1)+.2*np.sum(np.diff(p,axis=1)**2,axis=1)
    f=(p.min(axis=1)<=np.pi-p0)|(p.max(axis=1)>=3*np.pi-p0)|(e>=barrier)
    fail+=int(f.sum());guard+=int(bad.sum());joint+=int((f|bad).sum())
    maxp=max(maxp,float(np.max(np.abs(p))));maxv=max(maxv,float(np.max(np.abs(v))))
out={'n':N,'seed':seed,'h':dt,'steps':3400,'terminal_failure':fail,'grid_guard_failure':guard,'union':joint,'one_sided_CP_99':float(betadist.ppf(.99,joint+1,N-joint)) if joint<N else 1.,'theta':float(theta),'transition':{'E':E,'A':A,'B':B,'C':C,'sp':sp,'c':c,'sv':sv},'runtime_s':time.perf_counter()-start,'python':sys.version,'scipy':scipy.__version__,'scope':'floating-point ideal reference transition simulation; no roundoff-certified random sampler or hardware claim'}
pathlib.Path('r05_reference_results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
