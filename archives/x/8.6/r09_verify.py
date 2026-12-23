"""Independent floating-point diagnostics; analytic certificates are in the Fraction scripts."""
import numpy as np, scipy, json, platform
from scipy.integrate import solve_ivp, trapezoid
from numpy.polynomial import Polynomial
from pathlib import Path
root=Path(__file__).resolve().parent
j=json.loads((root/'r09_certificate.json').read_text()); dr=json.loads((root/'r09_ring_delay.json').read_text())
R={k:v['decimal'] for k,v in j['rates'].items()}; d={k:v['decimal'] for k,v in j['design'].items()}
g,ki,ke,k,h,kl,gs,gp,Ts,r,trans=[R[key] for key in ['g','ki','ke','k','h','kl','gs','gp','Ts','r','trans']]
T=d['T']; A=np.sqrt(d['A2']); f=Polynomial([0,0,16,-32,16]); y=(f.deriv()/T+k*f/2)/g
# Analytic convolution of polynomial with exponential; normalized time x=t/T.
def particular(p,rate):
    return sum(((-1/(rate*T))**n*p.deriv(n) for n in range(p.degree()+1)),Polynomial([0]))/rate
bp=h*particular(y,kl/2)
def b0(t):
    return A*(bp(t/T)-bp(0)*np.exp(-kl*t/2))
def c0(t):return A*f(t/T)
def y0(t):return A*y(t/T)
def dy0(t):return A*y.deriv()(t/T)/T
def zrhs(t,z):return [-gs*z[0]-2*y0(t)*(dy0(t)+y0(t)/2+g*c0(t)+h*b0(t))]
z=solve_ivp(zrhs,[0,T],[1.],method='DOP853',rtol=2e-12,atol=2e-14,dense_output=True,max_step=T/100)
assert z.success

def ctrl(t):return -(dy0(t)+y0(t)/2+g*c0(t)+h*b0(t))/np.sqrt(z.sol(t)[0])

def rhs(t,w,u=0.):
    c,e,b,s=w[:4]; O=ctrl(t); v=np.sqrt(ke)*c-u
    return [-k*c/2+g*e+np.sqrt(ke)*u,-e/2-g*c-h*b-O*s,-kl*b/2+h*e,O*e-gs*s/2,v*v,ki*c*c+e*e+kl*b*b+gs*s*s]

Y=[0.,0.,0.,1.,0.,0.]; tgrid=np.linspace(0,T,2049)
a=solve_ivp(rhs,[0,T],Y,method='Radau',rtol=1e-9,atol=1e-12,dense_output=True,max_step=T/100)
assert a.success
v=a.sol(tgrid); ref=np.array([c0(tgrid),y0(tgrid),b0(tgrid),np.sqrt(z.sol(tgrid)[0])]); err=np.max(np.abs(v[:4]-ref)); read=a.y[4,-1]; ledger=np.sum(a.y[:4,-1]**2)+a.y[4,-1]+a.y[5,-1]-1
assert err<2e-6 and abs(ledger)<1e-8 and abs(read-d['eta_read'])<1e-8
# Time-domain method of steps for the separate external coherent reflector.
feedback=[]
for M in [4,8,16]:
    delay=T/M; segs=[]; end=np.array(Y); 
    def out(t,i):
        if i<0:return 0.
        return np.sqrt(ke)*segs[i].sol(t)[0]-r*out(t-delay,i-1)
    for i in range(M):
        lo=i*delay; hi=(i+1)*delay
        sol=solve_ivp(lambda t,w:rhs(t,w,r*out(t-delay,i-1)),[lo,hi],end,method='Radau',rtol=3e-8,atol=1e-11,dense_output=True,max_step=delay/16)
        assert sol.success
        segs.append(sol); end=sol.y[:,-1]
    transmitted=(1-r*r)*end[4]
    assert transmitted>=d['eta_read']*(1-r)/(1+r)-1e-8
    feedback.append(dict(delay=delay,transmitted=transmitted,lower=d['eta_read']*(1-r)/(1+r)))
# Independently evaluate the discrete loop driven by prescribed optical waveform.
# 2400 terms; neglected geometrical tail < 1e-25 for these rates. This is not a full delay-dynamics integration.
tau=dr['delay_certificate']['tau']['decimal']; aa=k/2; a0=np.exp(-aa*tau); n=np.arange(2401); lag=n*tau; weights=a0**n
# Reference R e from exact polynomial exponential convolution.
Rp=particular(y,aa)
qgrid=np.linspace(0,T,4001); qgrid=np.r_[qgrid,T+np.linspace(tau,800*tau,800)]; qgrid=np.unique(qgrid)
def compact(u):
    return np.where((u>=0)&(u<=T),A*y(np.clip(u/T,0,1)),0.)
rt=[]
for block in np.array_split(qgrid,50): rt.extend(tau*(compact(block[:,None]-lag[None,:])@weights))
rt=np.asarray(rt); trap=rt-tau/2*compact(qgrid)
rc=np.where(qgrid<=T,A*(Rp(np.minimum(qgrid,T)/T)-Rp(0)*np.exp(-aa*np.minimum(qgrid,T))),0.)
forcing=g*g*trapezoid(np.abs(trap-rc),qgrid)
assert forcing<=dr['delay_certificate']['amplitude_error_upper']['decimal']*1.001
pe=ke/k*(-np.expm1(-k*tau)); ring_out=np.sqrt(g*g*tau*pe)/tau*rt
ring_prescribed=trapezoid(ring_out**2,qgrid)
assert ring_prescribed>=read-1e-6
# All-frequency output comparison for the exact geometric transfer function.
vfreq=np.r_[0., np.geomspace(1e-7,1e3,2000)]; x=aa*tau
ratio2=(-np.expm1(-2*x)/(2*x))*(x*x+vfreq*vfreq)/(np.expm1(-x)**2+4*np.exp(-x)*np.sin(vfreq/2)**2)
assert ratio2.min()>=1-1e-12
res=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,reference_read_probability=read,amplitude_max_error=float(err),energy_ledger_error=float(ledger),min_spin_probability=float(np.min(z.sol(tgrid)[0])),max_control=float(np.max(np.abs([ctrl(t) for t in tgrid]))),feedback=feedback,prescribed_ring_L1_forcing_numeric=float(forcing),prescribed_ring_output_probability=float(ring_prescribed),transfer_ratio2_min=float(ratio2.min()),notes='Numerical diagnostics, not interval arithmetic. Delayed ring driven by prescribed source, not full DDE trajectory.')
(root/'r09_verification.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
