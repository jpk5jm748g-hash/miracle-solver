"""R09: independent numerical diagnostics; no interval or external solver."""
from pathlib import Path
from itertools import combinations, permutations
import numpy as np
from scipy.linalg import eigh, expm
from numpy.polynomial.hermite import hermgauss
import scipy, platform, json, csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results'; FIG=ROOT/'figures'
rng=np.random.default_rng(20261213); sigma=.8
perms=[(s,(-1)**sum(s[i]>s[j] for i in range(3) for j in range(i+1,3))) for s in permutations(range(3))]
def amp(p,q):
    a=0.
    for s,sign in perms:
        d=(q-p[...,list(s)])**2
        a+=sign*sum(np.exp(-sigma*sigma*(d[...,i]+d[...,j])/2) for i,j in [(0,1),(0,2),(1,2)])
    return 2*np.pi*sigma*sigma*a
# Local collision charts with two separated partners.
x=rng.uniform(-12,12,10000); y=x+rng.uniform(-.003,.003,len(x)); a=rng.uniform(-1.2,-.8,len(x)); b=rng.uniform(.8,1.2,len(x))
s=x+a+b-y; r=2*(x*x+a*a+b*b-y*y)-s*s
assert r.min()>0
ap=(s-np.sqrt(r))/2; bp=(s+np.sqrt(r))/2
p=np.stack([x,a,b],-1); q=np.stack([y,ap,bp],-1)
errP=float(np.max(abs(p.sum(-1)-q.sum(-1)))); errE=float(np.max(abs((p*p).sum(-1)-(q*q).sum(-1)))); jac=abs((b-a)/(bp-ap))
assert errP<1e-12 and errE<1e-11 and jac.min()>.5
# Open transition between disjoint occupied intervals and their complement.
axis=np.ones(3)/np.sqrt(3); p0=np.array([-1.97,-1.03,1.03]); th=-.1
q0=np.cos(th)*p0+np.sin(th)*np.cross(axis,p0)+(1-np.cos(th))*axis*(axis@p0)
occ=lambda z:((z>=-2)&(z<=-1))|((z>=1)&(z<=2))
assert occ(p0).all() and not occ(q0).any()
blocked_amp=float(abs(amp(p0,q0))); assert blocked_amp>1e-8
# Actual Gaussian matrix elements in N=3, P=0 hard-core ring, finite momentum projection.
L=2*np.pi; modes=np.array([p for p in combinations(range(-9,10),3) if sum(p)==0],dtype=float)
energy=(modes*modes).sum(1); E=14.; inside=np.where(energy==E)[0]; outside=np.where(energy!=E)[0]
assert len(inside)==2
V=amp(modes[:,None,:],modes[None,:,:])/L**2; assert np.max(abs(V-V.T))<1e-13
A=V[np.ix_(inside,inside)]; W=V[np.ix_(outside,inside)]; B=-(W.T/(energy[outside]-E))@W
av,au=eigh(A); Bdiag=au@np.diag(np.diag(au.T@B@au))@au.T
basis=np.eye(len(modes))[:,inside]; tau=1./np.linalg.norm(B,2); rows=[]
for lam in [.4,.2,.1,.05,.025]:
    t=tau/lam**2; vals,vecs=eigh(np.diag(energy-E)+lam*V)
    exact=(vecs*np.exp(-1j*t*vals))@(vecs.T@basis)
    first=basis@expm(-1j*t*lam*A); second=basis@expm(-1j*t*(lam*A+lam**2*B))
    rot=expm(1j*t*lam*A)@basis.T@exact
    rows.append(dict(lam=lam,time=t,first_error=float(np.linalg.norm(exact-first,2)),second_error=float(np.linalg.norm(exact-second,2)),rotating_error=float(np.linalg.norm(rot-expm(-1j*tau*Bdiag),2))))
assert rows[-1]['second_error']<rows[0]['second_error'] and rows[-1]['second_error']<rows[-1]['first_error']
# Phase-kick measurement energy on a ring: Fourier differentiation, normalized wavefunction.
Ngrid=1024; xx=np.arange(Ngrid)*2*np.pi/Ngrid; k=np.fft.fftfreq(Ngrid,1/Ngrid)
psi=(1+.3*np.cos(xx)+.2j*np.sin(2*xx)); psi=psi/np.sqrt(np.mean(abs(psi)**2)); obs=.6*np.cos(xx)+.2*np.sin(2*xx); deriv=-.6*np.sin(xx)+.4*np.cos(2*xx)
kin=lambda z:np.sum(k*k*abs(np.fft.fft(z)/Ngrid)**2)
E0=kin(psi); nodes,weights=hermgauss(48); meas=[]
for delta in [.8,.4,.2,.1]:
    avg=sum(w*kin(psi*np.exp(1j*y*obs/(np.sqrt(2)*delta))) for y,w in zip(nodes,weights))/np.sqrt(np.pi)
    expected=float(np.mean(abs(psi)**2*deriv**2)/(4*delta**2)); residual=float(abs(avg-E0-expected))
    meas.append(dict(delta=delta,energy_injection=float(avg-E0),formula=expected,residual=residual))
assert max(r['residual'] for r in meas)<1e-10
# Gaussian instrument characteristic-map identity in a noncommuting three-level example.
vals=np.array([-1.,.3,1.7]); rho0=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); rho=rho0@rho0.conj().T; rho/=np.trace(rho)
delta=.35; s=.9; z,w=np.polynomial.legendre.leggauss(240); z=6*z; w=6*w
K=np.exp(-(z[:,None]-vals[None,:])**2/(4*delta**2))/(2*np.pi*delta**2)**.25
numeric=np.einsum('x,xi,xj,ij->ij',w*np.exp(1j*s*z),K,K,rho)
analytic=rho*np.exp(-((vals[:,None]-vals[None,:])**2)/(8*delta**2)-delta**2*s*s/2+1j*s*(vals[:,None]+vals[None,:])/2)
instrument_error=float(np.max(abs(numeric-analytic))); assert instrument_error<1e-12
for name,data in [('r09_block_dynamics',rows),('r09_measurement',meas)]:
    with open(OUT/(name+'.csv'),'w') as f:
        wr=csv.DictWriter(f,fieldnames=data[0].keys());wr.writeheader();wr.writerows(data)
fig,ax=plt.subplots(figsize=(6,3.7));
for col,label in [('first_error','First-order block'),('second_error','Second-order block'),('rotating_error','Rotating-frame limit')]: ax.loglog([r['lam'] for r in rows],[r[col] for r in rows],'o-',label=label)
ax.set_xlabel('Coupling');ax.set_ylabel('Operator norm error');ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout();fig.savefig(FIG/'r09_block.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6,3.4));ax.loglog([r['delta'] for r in meas],[r['energy_injection'] for r in meas],'o',label='Phase-kick quadrature');ax.loglog([r['delta'] for r in meas],[r['formula'] for r in meas],'-',label='Exact formula');ax.set_xlabel('Measurement resolution');ax.set_ylabel('Energy injection');ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout();fig.savefig(FIG/'r09_measurement.pdf');plt.close(fig)
result=dict(status='PASS',parameters=dict(sigma=sigma,L=L,seed=20261213),environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),chart=dict(samples=len(x),momentum_error=errP,energy_error=errE,jacobian_min=float(jac.min()),jacobian_max=float(jac.max())),indicator=dict(p=p0.tolist(),q=q0.tolist(),amplitude=blocked_amp),block=dict(dimension=len(modes),energy=E,cluster_dimension=len(inside),gap=float(min(abs(energy[outside]-E))),A=A.tolist(),B=B.tolist(),tau=tau,rows=rows),measurement=meas,instrument_error=instrument_error,scope='Ordinary floating-point diagnostics; truncated hard-core matrix, not a continuum or kinetic-limit certificate.')
(OUT/'verification_r09.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
