"""R08 floating-point cross-checks; not a nonlinear time integration or interval certificate."""
from pathlib import Path
import csv,json,platform
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import expit
from scipy.linalg import solve
from itertools import permutations
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results'; FIG=ROOT/'figures'
sigma=.8; beta=1.; mu=0.; kap=np.pi/(72*np.sqrt(3)*(2*np.pi)**5)
f=lambda x:expit(-x*x)
M=2*quad(lambda x:f(x),0,np.inf,epsabs=1e-12)[0]; E=2*quad(lambda x:x*x*f(x),0,np.inf,epsabs=1e-12)[0]
a=(M/2+np.sqrt(3*E/M))/2; delta=E-M*a*a/3
assert a>M/2 and delta>0
ag=sigma*sigma/6; C0=2*np.pi+np.pi*np.sqrt(np.pi)/np.sqrt(8*ag)
K0=6*kap*(6*np.pi*sigma*sigma)**2*36*C0
C=K0*(2*np.sqrt(2)*M*M+16*M*E)
perms=[(s,(-1)**sum(s[i]>s[j] for i in range(3) for j in range(i+1,3))) for s in permutations(range(3))]
def amp(p,q):
    ans=0.
    for s,sign in perms:
        d=(q-p[...,list(s)])**2
        ans+=sign*(np.exp(-sigma*sigma*(d[...,0]+d[...,1])/2)+np.exp(-sigma*sigma*(d[...,0]+d[...,2])/2)+np.exp(-sigma*sigma*(d[...,1]+d[...,2])/2))
    return 2*np.pi*sigma*sigma*ans
z,g=np.polynomial.legendre.leggauss(8)
e1=np.array([1.,-1.,0.])/np.sqrt(2); e2=np.array([1.,1.,-2.])/np.sqrt(6)
rows=[]
for R in [8,16,32,64,128]:
    J=R*R+R+1/3; b=delta/(2*(J-a*a/3)); d=(M-2*b)/(2*a)
    assert 0<b<1 and 0<d<1
    occ=lambda x: np.where(np.abs(x)<=a,d,np.where((np.abs(x)>=R)&(np.abs(x)<=R+1),b,0.))
    mass=2*a*d+2*b; en=2*a**3*d/3+2*b*J
    assert abs(mass-M)<1e-12 and abs(en-E)<1e-12
    nodes=np.concatenate([a*z,R+.5+.5*z,-R-.5+.5*z]); wg=np.concatenate([a*g*d,.5*g*b,.5*g*b]); A0,B0=np.meshgrid(nodes,nodes,indexing='ij'); wg2=(wg[:,None]*wg[None,:]).reshape(-1)
    x=R+.5; p=np.stack([np.full_like(A0,x),A0,B0],-1).reshape(-1,1,3)
    center=p.mean(-1,keepdims=True); rad=np.linalg.norm(p-center,axis=-1,keepdims=True)
    losses=[]
    for nt in [max(512,16*R),max(1024,32*R)]:
        val=0.
        for chunk in np.array_split(np.arange(nt),int(np.ceil(nt/128))):
            th=2*np.pi*chunk/nt; cir=np.cos(th)[:,None]*e1+np.sin(th)[:,None]*e2
            q=center+rad*cir[None,:,:]
            val+=np.sum(wg2[:,None]*amp(p,q)**2*np.prod(1-occ(q),axis=-1))*(2*np.pi/nt)*6*kap
        losses.append(float(val))
    assert losses[-1] <= C/(1+x)*(1+1e-10)
    t=(1+R)*np.log(2)/C; tailE=2*b*J
    tail_term=2*np.exp(mu)*quad(lambda p:np.exp(-p*p/2),R,R+1)[0]
    kl_lb=.25*tailE-tail_term
    rows.append(dict(R=R,core_height=d,tail_height=b,mass=mass,energy=en,tail_energy=tailE,loss_coarse=losses[0],loss_fine=losses[1],analytic_loss_upper=C/(1+x),guaranteed_half_survival_time=t,relative_entropy_lower_bound=kl_lb))
print('packet rows',rows,flush=True)
bethe=[]; Ktarget=50.; s=1/(10*(Ktarget+2*np.pi/3))
for m in [1,3,9,21,43,85]:
    N=3*m; L=float(N); D=int(np.ceil(Ktarget*L/(2*np.pi))); K=2*np.pi*D/L
    grid=np.arange(-(m//2),m//2+1,dtype=int)
    I=np.concatenate([-2*D+grid,-D+grid,3*D+grid]); assert I.sum()==0 and len(np.unique(I))==N
    k=2*np.pi*I/L; c=1.
    for it in range(30):
        dk=k[:,None]-k[None,:]; res=L*k+np.sum(2*np.arctan(dk/c),axis=1)-2*np.pi*I
        if np.max(np.abs(res))<2e-10: break
        ker=2*c/(c*c+dk*dk); H=np.diag(L+ker.sum(1))-ker; k-=solve(H,res,assume_a='pos')
    I2=-I[::-1]; k2=-k[::-1]; res2=L*k2+np.sum(2*np.arctan((k2[:,None]-k2[None,:])/c),axis=1)-2*np.pi*I2
    cubic=float(np.mean(k**3)); qsin=float(np.mean(np.sin(s*k))); var=qsin*qsin
    assert np.max(np.abs(res))<1e-8 and np.max(np.abs(res2))<1e-8 and cubic>=3*K**3 and abs(qsin)>=s**3*K**3/4
    bethe.append(dict(N=N,L=L,K=K,energy_density=float(np.sum(k*k)/L),momentum=float(k.sum()),reflected_energy_difference=float(abs(np.sum(k*k)-np.sum(k2*k2))),cubic_charge_density=cubic,fourier_charge_density=qsin,mixture_fourier_charge_variance=var,max_residual=float(max(abs(res).max(),abs(res2).max()))))
print('Bethe parity',bethe,flush=True)
gamma=.7; spec=[]
for z0 in [.02,.1,.5,1.,3.]:
    cdf=2/np.pi*np.arctan(z0/gamma); ab=quad(lambda w:2*gamma/np.pi/(gamma*gamma+w*w)*z0*z0/(z0*z0+w*w),0,np.inf,epsabs=1e-12)[0]
    assert abs(ab-z0/(z0+gamma))<1e-11
    spec.append(dict(z=z0,cauchy_interval_mass=float(cdf),abel=ab,exact_abel=z0/(z0+gamma)))
def save(name,data):
    with (OUT/name).open('w',newline='') as fh:
        wr=csv.DictWriter(fh,fieldnames=data[0].keys());wr.writeheader();wr.writerows(data)
save('r08_packets.csv',rows);save('r08_bethe.csv',bethe);save('r08_spectral.csv',spec)
fig,ax=plt.subplots(figsize=(6.5,3.4)); ax.loglog([r['R'] for r in rows],[r['loss_fine'] for r in rows],'o-',label='Initial loss quadrature');ax.loglog([r['R'] for r in rows],[r['analytic_loss_upper'] for r in rows],'s--',label='Proved upper bound');ax.set(xlabel='Packet momentum R',ylabel='Loss coefficient at R+1/2');ax.legend();ax.grid(True,which='both',alpha=.2);fig.tight_layout();fig.savefig(FIG/'r08_loss.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.5,3.4));ax.semilogx([r['R'] for r in rows],[r['tail_energy'] for r in rows],'o-',label='Initial tail energy');ax.semilogx([r['R'] for r in rows],[r['relative_entropy_lower_bound'] for r in rows],'s-',label='Proved entropy lower bound');ax.set(xlabel='Packet momentum R',ylabel='Energy or entropy (dimensionless)');ax.grid(True,alpha=.2);ax.legend();fig.tight_layout();fig.savefig(FIG/'r08_packet.pdf');plt.close(fig)
# Time-dependent exact characteristic solution of the equilibrium Euler flux.
from scipy.optimize import brentq
A=E/M**3; c0=np.sqrt(12*A); wave=[]; xgrid=np.linspace(0,2*np.pi,257)[:-1]
for t in [0.,.5,1.,1.5,1.8,1.95,1.99]:
    xi=np.array([brentq(lambda y:y+t*(2+.5*np.sin(y))-x,x-2.5*t-1e-10,x-1.5*t+1e-10,xtol=1e-13) for x in xgrid])
    r=2+.5*np.sin(xi); rx=.5*np.cos(xi)/(1+.5*t*np.cos(xi)); rt=-r*rx
    mass=r/(2*c0); U=r/2; mx=rx/(2*c0); mt=rt/(2*c0); ux=rx/2; ut=rt/2
    P=mass*U/2; pt=(mt*U+mass*ut)/2; en=A*mass**3+mass*U**2/4
    ex=3*A*mass**2*mx+mx*U**2/4+mass*U*ux/2; et=3*A*mass**2*mt+mt*U**2/4+mass*U*ut/2
    flux_ex=ux*(3*en-mass*U**2/2)+U*(3*ex-mx*U**2/2-mass*U*ux)
    residual=float(max(np.max(np.abs(mt+mx*U+mass*ux)),np.max(np.abs(pt+2*ex)),np.max(np.abs(et+flux_ex))))
    assert residual<1e-10 and mass.min()>0
    wave.append(dict(t=t,max_sample_gradient=float(np.max(np.abs(rx))),exact_gradient_sup=.5/(1-.5*t),min_density=float(mass.min()),flux_residual=residual,shock_time=2.))
save('r08_euler_simple_wave.csv',wave)
fig,ax=plt.subplots(figsize=(6.5,3.4)); ax.semilogy([v['t'] for v in wave],[v['exact_gradient_sup'] for v in wave],'o-',label='Exact gradient supremum');ax.axvline(2,color='gray',linestyle='--',label='Shock time');ax.set(xlabel='Time',ylabel='Gradient magnitude');ax.legend();ax.grid(True,alpha=.2);fig.tight_layout();fig.savefig(FIG/'r08_shock.pdf');plt.close(fig)
print('Euler simple wave',wave,flush=True)
result=dict(status='PASS',environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),parameters=dict(beta=beta,mu=mu,sigma=sigma,M=M,E=E,core_halfwidth=a,excess_energy=delta,loss_constant=C,Ktarget=Ktarget,frequency=s),packets=rows,bethe=bethe,spectral=spec,euler_simple_wave=wave,scope='Local floating-point diagnostics. Survival and entropy values are evaluated analytic bounds, not simulated time histories. No external solver or formal certification.')
(OUT/'verification_r08.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',flush=True)
