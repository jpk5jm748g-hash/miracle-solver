"""Independent incident-field quadrature, not a full-wave solver or interval proof."""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss
import mpmath as mp
from pathlib import Path
D=Path(__file__).parent
cert=json.loads((D/'r05_certificate.json').read_text())
R=.25; a=.05; Re=1.25

def incident(points,N,alternating=True):
    ang=np.arange(N)*2*np.pi/N
    source=Re*np.stack((np.cos(ang),np.sin(ang),np.zeros(N)),axis=1)
    c=(((-1.)**np.arange(N)) if alternating else np.ones(N))/np.sqrt(N)
    dif=points[:,None,:]-source[None,:,:]; r=np.linalg.norm(dif,axis=-1)
    v=( -1-3j/r+3/r**2 )[:,:,None]*dif*dif[:,:,2,None]/r[:,:,None]**2
    v[:,:,2]+=1+1j/r-1/r**2
    return np.sum(v*(np.exp(1j*r)/(4*np.pi*r)*c[None,:])[:,:,None],axis=1)

def integrate(n,N,alt):
    x,w=leggauss(n); s=a*(x+1)/2; ws=a*w/2
    th=np.arange(2*n)*np.pi/n; ph=np.arange(n)*2*np.pi/(N*n)
    ss,tt,pp=np.meshgrid(s,th,ph,indexing='ij'); rho=R+ss*np.cos(tt)
    p=np.stack((rho*np.cos(pp),rho*np.sin(pp),ss*np.sin(tt)),axis=-1).reshape(-1,3)
    v=incident(p,N,alt).reshape(n,2*n,n,3)
    return float(np.sum(np.sum(abs(v)**2,axis=-1)*rho*ss*ws[:,None,None])*(np.pi/n)*(2*np.pi/n))
rows=[]
for N in (8,16,24,32):
    vv=[integrate(n,N,True) for n in (10,16,24)]
    b=next(r for r in cert['ring'] if r['N']==N)['nominal_tau_14fs']['incident_L2_squared']['float_display']
    assert max(vv)<b
    rows.append({'N':N,'point_equivalent_incident_L2_squared':vv,'exact_upper':b,'relative_last_change':abs(vv[-1]-vv[-2])/vv[-1]})
mp.mp.dps=80
p=[mp.mpf('.29'),mp.mpf('.01'),mp.mpf('.02')]
N=32; vv=[mp.mpc(0)]*3
for j in range(N):
    ang=2*mp.pi*j/N; d=[p[0]-mp.mpf('1.25')*mp.cos(ang),p[1]-mp.mpf('1.25')*mp.sin(ang),p[2]]
    r=mp.sqrt(sum(x*x for x in d)); factor=(-1)**j/mp.sqrt(N)*mp.exp(1j*r)/(4*mp.pi*r)
    for i in range(3): vv[i]+=factor*((1+1j/r-1/r**2)*(i==2)+(-1-3j/r+3/r**2)*d[i]*d[2]/r**2)
npv=incident(np.array([list(map(float,p))]),N)[0]
err=np.linalg.norm(npv-np.array([complex(v) for v in vv]))
result={'numpy':np.__version__,'mpmath':mp.__version__,'python':sys.version,'quadrature_orders':[10,16,24],'ring':rows,'sample_point':[str(x) for x in p],'sample_mp_abs':mp.nstr(mp.sqrt(sum(abs(v)**2 for v in vv)),30),'sample_double_absolute_error':float(err),'bright_N32_incident_norm_squared_diagnostic':integrate(24,32,False),'scope':'Incident free-space field only, h(q)=1 point-equivalent factor; floating-point quadrature diagnostics, no induced polarization solved.'}
(D/'r05_verification.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
