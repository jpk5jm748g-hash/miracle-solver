"""V8 synthetic cross-checks. Analytic proofs are in V8_THEORETICAL_CLOSURE.tex.
No finite-K joint scaling simulation, no measured data, no true slip-rate computation.
"""
import json, math
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy.optimize import brentq
from scipy.special import hyp1f1
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
fig=root/'figures'; res=root/'results'
# Exact rational checks for persistence and deterministic comparison.
P=Q(12,5); Gmax=Q(11,5); delta=Q(1,20); ne=P/(1+delta); nc=Q(9,4)
assert Gmax<nc<ne and 1-nc/ne==Q(1,64)
t0=20/21*math.log(64); floor=float(delta)*math.exp(-float(Gmax)*t0)
C=Q(64); alpha=Q(1,25); K0=Q(120); B0=Q(14)
r=alpha/(C*C*K0); old=Q(1,768000*256)
assert r==Q(1,12288000) and r/old==16 and C*r<Q(1,10)
# OU ground eigenvalue, numerical shooting plus independent variational bounds.
def ou(B):
    base=math.pi**2/(4*B*B)
    lower=max(math.exp(-B*B/2)*base,base-.5)
    upper=base-.5+B*B/4*(1/3-2/math.pi**2)
    def fun(l): return hyp1f1(-l/2,.5,B*B/2)
    # The smallest eigenvalue is >= lower and <= upper. For the range below,
    # the upper bound lies below the second Dirichlet eigenvalue by min-max.
    second_lower=4*base-.5
    assert upper<second_lower
    ans=brentq(fun,max(0,lower-1e-10),upper+1e-10,xtol=1e-13)
    assert lower-1e-10<=ans<=upper+1e-10
    return lower,ans,upper,abs(fun(ans))
bs=np.linspace(.5,2.5,81); vals=np.array([ou(b) for b in bs])
fig1,ax=plt.subplots(figsize=(6.4,3.45)); ax.fill_between(bs,vals[:,0],vals[:,2],alpha=.19,label='Analytic Rayleigh bracket');ax.plot(bs,vals[:,1],label='Even shooting root');ax.set(xlabel=r'Noise budget $b/\sigma$',ylabel=r'Envelope decay exponent $\lambda/a$');ax.set_yscale('log');ax.legend(fontsize=9);fig1.tight_layout();fig1.savefig(fig/'v8_ou_envelope.pdf');plt.close(fig1)
# Full selected-channel lattice, raw sample OU detuning, deterministic sample-driven RK4.
J=16; L=16.; h=L/J; D=.5; kappa=.1; gamma=1.; gr=.45; g=1.; R=1.; pump=2.4; qstar=7.5*2*np.pi/L
U=np.roll(np.eye(J),-1,axis=0); U[-1,0]=-1
I=np.eye(J); Bq=(2*I-np.exp(-1j*qstar*h)*U-np.exp(1j*qstar*h)*U.conj().T)/h**2
Bz=(2*I-U-U.conj().T)/h**2
G=gamma*I+2*kappa*Bq; H=D*Bz
assert np.linalg.eigvalsh(G).min()>0 and np.linalg.eigvalsh(G).max()<float(Gmax)
# Note: transverse channel identically zero is an invariant subspace; Gmax in theorem includes its eta.
rng=np.random.default_rng(20261126); dt=.01; end=24.; ns=int(round(end/dt)); a=1.1; sig=2.5
xi=np.zeros((ns+1,J));xi[0]=rng.normal(0,sig,J)
fac=np.exp(-a*dt); st=sig*np.sqrt(1-fac**2)
for i in range(ns): xi[i+1]=fac*xi[i]+st*rng.normal(size=J)
z0=np.sqrt(.001/J)*np.exp(1j*qstar*np.arange(J)*h); n0=np.zeros(J)
def rhs(z,n,V):
    rho=np.abs(z)**2
    return (-1j*(H@z)-.5*(G@z)+(-1j*(g*rho+gr*n+V)+R*n/2)*z,pump-(1+R*rho)*n)
def sim(sub):
    z=z0.copy(); n=n0.copy(); mass=[float(np.vdot(z,z).real)]; min_n=0.; max_E=mass[0]; step=dt/sub
    for i in range(ns):
        for s in range(sub):
            va=xi[i]+(xi[i+1]-xi[i])*s/sub; vb=xi[i]+(xi[i+1]-xi[i])*(s+1)/sub; vm=(va+vb)/2
            kz,kn=rhs(z,n,va); lz,ln=rhs(z+step*kz/2,n+step*kn/2,vm); mz,mn=rhs(z+step*lz/2,n+step*ln/2,vm); nz,nn=rhs(z+step*mz,n+step*mn,vb)
            z+=step*(kz+2*lz+2*mz+nz)/6; n+=step*(kn+2*ln+2*mn+nn)/6
            min_n=min(min_n,float(n.min())); max_E=max(max_E,float(np.vdot(z,z).real+n.sum()))
        mass.append(float(np.vdot(z,z).real))
    return np.array(mass),min_n,max_E
m1,n1,e1=sim(1); m2,n2,e2=sim(2)
assert min(m2)>=.001*math.exp(-float(Gmax)*t0) and n2>=-1e-12 and e2<=J*pump+1e-7
assert np.max(np.abs(m1-m2))<1e-3
# Long-wave phase branch. Exact rational coefficients and numerical eigenvalues.
nu=Q(1,10)+2*Q(1,2)*(Q(12,5)-Q(9,20)); tilt=-2*Q(1,2)+4*Q(1,10)*Q(12,5)-4*Q(1,10)*Q(9,20)
assert nu==Q(41,20) and tilt==Q(-11,50)
ks=np.geomspace(1e-4,.05,85)
def branch(k):
    d=.1*k*k; c=2*D*qstar*k
    mat=np.array([[-d-1j*c,D*k*k,.5],[-D*k*k-2.8,-d-1j*c,-.45],[-2.8,0,-2.4]],complex)
    roots=np.linalg.eigvals(mat); return roots[np.argmin(abs(roots+1j*c))]
rat=np.array([-branch(k).real/k**2 for k in ks]); assert abs(rat[0]-float(nu))<1e-5
fig2,ax=plt.subplots(figsize=(6.4,3.45));ax.semilogx(ks,rat,label='Fourier eigenvalue');ax.axhline(float(nu),ls='--',label=r'Analytic $\nu=2.05$');ax.set(xlabel='Wave number $k$',ylabel=r'$-\mathrm{Re}\,\lambda_\phi/k^2$');ax.legend(fontsize=9);fig2.tight_layout();fig2.savefig(fig/'v8_phase_branch.pdf');plt.close(fig2)
# Plane-wave tilt finite difference (symmetric to cancel advection).
def om(p): return D*(qstar+p)**2+g*(pump/(gamma+2*kappa*p*p)-1)+gr*(gamma+2*kappa*p*p)
eps=1e-3; tilt_fd=-(om(eps)-2*om(0)+om(-eps))/eps**2; assert abs(tilt_fd-float(tilt))<1e-6
# Exact linear Gaussian coherence; finite ring Fourier sums and independent integral.
A=.2; nu_f=float(nu); ts=np.linspace(0,40,161); exact=np.exp(-A*np.sqrt(ts/(math.pi*nu_f)))
fig3,ax=plt.subplots(figsize=(6.4,3.45)); errs={}
for ell in (32,128,512):
    kk=2*np.pi*np.arange(1,50001)/ell
    y=np.exp(-2*A/(nu_f*ell)*np.sum(-np.expm1(-nu_f*kk[:,None]**2*ts[None,:])/kk[:,None]**2,axis=0))
    ax.plot(ts,y,label=f'L={ell}'); errs[str(ell)]=float(np.max(abs(y-exact)))
assert errs['512']<errs['128']<errs['32']
ax.plot(ts,exact,'k--',label='Infinite ring limit');ax.set(xlabel='Time delay (comoving)',ylabel=r'$g^{(1)}$ phase factor');ax.legend(fontsize=9);fig3.tight_layout();fig3.savefig(fig/'v8_ew_limit.pdf');plt.close(fig3)
test_t=3.; integ=quad(lambda k: -math.expm1(-nu_f*k*k*test_t)/(k*k),0,np.inf,epsabs=1e-10)[0]/math.pi
assert abs(integ-math.sqrt(nu_f*test_t/math.pi))<1e-8
# Construct a completed transition on the same anti-periodic lattice.
# Conservative M uses full-spinor upper loss including transverse penalty.
rho=1.4; Estar=J*pump
Mstar=(4*D/h**2+float(Gmax)/2+(g+gr+R/2)*Estar)*np.sqrt(Estar)
Tstar=np.sqrt(rho)*np.cos(np.pi/J)/(4*Mstar)
angles=2*np.pi*(np.arange(J)-(J-1)/2)/J; Vcontrol=-angles/Tstar
zz=np.sqrt(rho)*np.exp(1j*qstar*np.arange(J)*h); nn=np.ones(J)
# Rotate out the fast potential to avoid an unnecessarily stiff integrator.
def rg(w,n,t):
    Uphase=np.exp(-1j*Vcontrol*t); z=Uphase*w
    dz,dn=rhs(z,n,np.zeros(J)); return np.conj(Uphase)*dz,dn
w=zz.copy(); n=nn.copy(); ds=Tstar/512
for m in range(512):
    t=m*ds
    a1,b1=rg(w,n,t); a2,b2=rg(w+ds*a1/2,n+ds*b1/2,t+ds/2); a3,b3=rg(w+ds*a2/2,n+ds*b2/2,t+ds/2); a4,b4=rg(w+ds*a3,n+ds*b3,t+ds)
    w+=ds*(a1+2*a2+2*a3+a4)/6; n+=ds*(b1+2*b2+2*b3+b4)/6
endenv=np.exp(-1j*Vcontrol*Tstar)*w*np.exp(-1j*qstar*np.arange(J)*h)
winding=np.angle(np.roll(endenv,-1)*np.conj(endenv)).sum()/(2*np.pi)
maxerr=float(np.max(abs(endenv-np.sqrt(rho)*np.exp(1j*angles))))
assert abs(winding-1)<1e-12 and maxerr<Mstar*Tstar
slip={'time':float(Tstar),'M_bound':float(Mstar),'final_relative_winding':float(winding),'maximum_vertex_error':maxerr,'certified_vertex_error_bound':float(Mstar*Tstar),'action_upper_unit_a_sigma':float(np.sum(Vcontrol**2*(.5+Tstar/4)))}
out={'scope':'synthetic checks only; OU envelope is not a true slip rate; no joint quantum simulation', 'persistence':{'J':J,'certified_total_density_floor':floor,'time_recovery':t0,'initial_mass':.001,'minimum_sampled_mass':float(m2.min()),'terminal_mass':float(m2[-1]),'max_sampled_energy':e2,'max_grid_step_refinement_difference':float(np.max(abs(m1-m2))),'max_abs_raw_OU_sample':float(abs(xi).max()),'noise_interpolation':'one seeded stationary OU sample, linearly interpolated between sampling times'},'constructed_completed_slip':slip,'radius':{'new':str(r),'new_decimal':float(r),'old_decimal':float(old),'factor':16,'true_no_slip_basin_upper':1},'OU_envelope':{str(b):{'lower':ou(b)[0],'root':ou(b)[1],'upper':ou(b)[2],'shooting_residual':ou(b)[3]} for b in (.5,1,1.5,2,2.5)},'phase':{'nu':float(nu),'smallest_k':float(ks[0]),'numerical_nu_at_smallest_k':float(rat[0]),'tilt':float(tilt),'tilt_fd':tilt_fd},'EW':{'finite_ring_max_abs_differences':errs,'integral_error':abs(integ-math.sqrt(nu_f*test_t/math.pi))}}
(res/'v8_verification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
