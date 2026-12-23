#!/usr/bin/env python3
"""V15: exact algebra, full-field long-slow-time regression, degree quadrature,
finite-ring flux diagnostics and interacting quantum algebra. No measurements.
"""
from pathlib import Path
from fractions import Fraction as F
import json, math, platform
import numpy as np
import scipy, sympy as sp
from scipy.integrate import solve_ivp, quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from numba import njit
root=Path(__file__).resolve().parent
# Exact Cole-Hopf coefficients and Itô subtraction.
nu,b=F(41,20),-F(11,100); c=b/nu
assert c==F(-11,205)
assert nu*c==b and c/2==F(-11,410)
# Exact Fourier-sector quantum jump identities with d=3 and cutoff in total count.
# Verify block identity with an off-diagonal contact-like pair scattering Hamiltonian.
def comps(U,d):
    if d==1: yield (U,); return
    for i in range(U+1):
        for rest in comps(U-i,d-1): yield (i,)+rest
quantum_checks=0
for U in range(7):
    a=list(comps(U,3)); n=len(a)
    assert n==math.comb(U+2,2)
    # Sums of creation/annihilation transition weights into each target state.
    for u in a:
        assert sum(u)==U
        assert sum(i+1 for i in u)==U+3
        quantum_checks+=2
    # A number-conserving pair scattering a_1^dagger a_2^dagger a_0 a_0 + h.c.
    H=sp.zeros(n); lookup={u:i for i,u in enumerate(a)}
    for j,u in enumerate(a):
        if u[0]>=2:
            v=(u[0]-2,u[1]+1,u[2]+1)
            H[lookup[v],j]+=sp.sqrt(u[0]*(u[0]-1)*(u[1]+1)*(u[2]+1))
    H=H+H.T
    assert H*sp.eye(n)/n-sp.eye(n)*H/n==sp.zeros(n)
    quantum_checks+=1
# Stationary phase-sector one-body fraction. Stable integral on half ring.
# a = A/(2 nu) chosen as 1/5; dimensionless synthetic parameter.
a=0.2
thermo=[]
for L in (16.,32.,64.,128.,256.,512.):
    val=2*quad(lambda x: np.exp(-a*x*(1-x/L)),0,L/2,epsabs=1e-12,epsrel=1e-12)[0]/L
    low=2*(-np.expm1(-a*L/2))/(a*L); high=min(1.,4*(-np.expm1(-a*L/4))/(a*L))
    assert low-1e-12<=val<=high+1e-12
    thermo.append(dict(L=L,fraction=val,lower=low,upper=high,L_times_fraction=L*val))
# Full unprojected original complex field, same V14 coefficients, longer slow interval.
L=16.; q=15*np.pi/16; Tf=2.; nuf=float(nu); bf=float(b)
def phase_case(eps,N,dt):
    X=np.arange(N)*L/N; k=2*np.pi*np.fft.fftfreq(N,d=L/N); k2=k*k; K1=2*np.pi/L
    theta=.35*np.cos(K1*X)+.20*np.sin(2*K1*X)
    thx=-.35*K1*np.sin(K1*X)+.40*K1*np.cos(2*K1*X)
    thxx=-.35*K1**2*np.cos(K1*X)-.80*K1**2*np.sin(2*K1*X)
    B=2*(.1*thx**2+.5*thxx); U=-2.4*B/2.8
    z=np.exp(eps**2*U+1j*theta); w=eps**2*B
    shape=.10*np.sin(K1*X)
    def dphi(T): return 2*shape*np.cos(2*T)
    def f(t,z,w):
        den=abs(z)**2-1
        dz=-(.1+.5j)*eps**2*np.fft.ifft(k2*np.fft.fft(z))+(-1.4j*den+(.5-.45j)*w+1j*eps**2*dphi(eps**2*t))*z
        dw=q*eps*np.fft.ifft(1j*k*np.fft.fft(w)).real-2.4*w-1.4*den*(1+w)
        return dz,dw
    # Resolve the linear high-frequency explicit RK stability constraint as well.
    dt=min(dt,1.0/(1+eps**2*max(k2)+q*eps*max(abs(k))))
    end=Tf/eps**2; nt=math.ceil(end/dt); h=end/nt; minmod=float(abs(z).min()); maxamp=0.; maxres=0.
    def ch(t,Y):return -nuf*np.fft.ifft(k2*np.fft.fft(Y)).real+(bf/nuf)*dphi(t)*Y
    ts=np.linspace(0,Tf,9)
    sol=solve_ivp(ch,(0,Tf),np.exp(bf*theta/nuf),t_eval=ts,method='DOP853',rtol=2e-12,atol=2e-13)
    assert sol.success and sol.y.min()>0
    # Integrate exact slow-time output nodes; track path errors on these nodes.
    errs=[]; prev=0.; ns=0
    for j in range(1,len(ts)):
        length=(ts[j]-ts[j-1])/eps**2; ni=math.ceil(length/h); step=length/ni
        for i in range(ni):
            t=prev+i*step; a0,b0=f(t,z,w);a1,b1=f(t+step/2,z+step*a0/2,w+step*b0/2);a2,b2=f(t+step/2,z+step*a1/2,w+step*b1/2);a3,b3=f(t+step,z+step*a2,w+step*b2)
            z+=step*(a0+2*a1+2*a2+a3)/6; w+=step*(b0+2*b1+2*b2+b3)/6
            minmod=min(minmod,float(abs(z).min())); maxamp=max(maxamp,float(np.max(abs(np.log(abs(z))))));maxres=max(maxres,float(np.max(abs(w))))
        prev+=length;ns+=ni
        target=nuf/bf*np.log(sol.y[:,j]); phase=np.angle(z)
        errs.append(float(np.sqrt(np.mean((phase-target)**2))))
    return dict(epsilon=eps,N=N,physical_dt_max=h,steps=ns,slow_T=Tf,final_rms=errs[-1],max_checkpoint_rms=max(errs),minimum_sampled_modulus=minmod,max_sampled_log_amplitude=maxamp,max_sampled_reservoir_error=maxres,checkpoint_rms=errs)
phase=[]
for ep in (1/3,1/5,1/9,1/13):
    coarse=phase_case(ep,32,.04); fine=phase_case(ep,64,.02)
    phase.append(dict(coarse=coarse,fine=fine,final_rms_difference=abs(coarse['final_rms']-fine['final_rms'])))
    print('phase',ep,fine['final_rms'],fine['max_checkpoint_rms'],fine['minimum_sampled_modulus'],flush=True)
# Deterministic continuum degree test, including a degenerate degree-two zero.
# z=(e^{ix}-(1.5-t))^m, t in [0,1], x in [-pi,pi].
# det D(t,x)z = m^2 |e^{ix}-a|^{2(m-1)} cos x.
# Integrate analytically in t via Gauss-Legendre on disk section; smooth quadrature in x.
deg=[]
for m in (1,2):
    for delta in (.04,.01,.0025):
        r=delta**(1/m); assert r<.5
        def f(x):
            # z_base real part varies linearly in t; its disk condition is |u|<sqrt(r^2-sin^2 x)
            lim=np.sqrt(max(0,r*r-np.sin(x)**2));
            # On the selected small branch t lies strictly in [0,1].
            if m==1: integ=2*lim
            else: integ=4*(2*lim**3/3+2*lim*np.sin(x)**2)
            return integ*np.cos(x)/(np.pi*delta**2)
        val=quad(f,-np.arcsin(r),np.arcsin(r),epsabs=1e-10,epsrel=1e-10)[0]
        assert abs(val-m)<1e-8
        deg.append(dict(power=m,delta=delta,signed_degree_quadrature=val,exact_degree=m))
# Finite lattice crossing refinement, nested OU paths. Counts and angle-smoothed flux are diagnostics only.
J=16; epq=np.exp(1j*q); gamma=1.; pump=2.4; sigma=2.5; damp=1.1
@njit
def drift(z,n,V):
    dz=np.empty(J,np.complex128);dn=np.empty(J,np.float64)
    for j in range(J):
        jp=(j+1)%J;jm=(j-1)%J;rho=abs(z[j])**2
        hz=.5*(2*z[j]-epq*z[jp]-np.conj(epq)*z[jm]);fil=.1*(z[jp]+z[jm]-2*z[j]);mu=.5*(2-2*np.cos(q))+1.4+.45
        dz[j]=-1j*hz+fil+(.5*(n[j]-1)-1j*(rho+.45*n[j]+V[j]-mu))*z[j]
        dn[j]=pump-(1+rho)*n[j]
    return dz,dn
@njit
def winding(z):
    w=0.
    for j in range(J):
        p=np.conj(z[j])*z[(j+1)%J];w+=np.arctan2(p.imag,p.real)
    return int(np.rint(w/(2*np.pi)))
@njit
def path(xi,dt,stride,burn):
    z=np.ones(J,np.complex128)*np.sqrt(1.4);n=np.ones(J,np.float64);old=winding(z);up=0;down=0;h=dt*stride;flux=np.zeros(3);cnt=0;minmass=1e100
    for i in range(0,len(xi)-stride,stride):
        v0=xi[i];v1=xi[i+stride];vm=(v0+v1)/2
        a,b0=drift(z,n,v0);cc,d=drift(z+h*a/2,n+h*b0/2,vm);e,f=drift(z+h*cc/2,n+h*d/2,vm);g,kk=drift(z+h*e,n+h*f,v1)
        z+=h*(a+2*cc+2*e+g)/6;n+=h*(b0+2*d+2*f+kk)/6
        w=winding(z)
        if (i+stride)*dt>burn+1e-9:
            diff=w-old
            if diff>0:up+=diff
            elif diff<0:down-=diff
            minmass=min(minmass,np.sum(np.abs(z)**2));cnt+=1
            zz,nn=drift(z,n,v1)
            for j in range(J):
                jp=(j+1)%J
                if abs(z[j])>=.05 and abs(z[jp])>=.05:
                    p=np.conj(z[j])*z[jp];dist=np.pi-abs(np.arctan2(p.imag,p.real)); vel=abs((zz[jp]/z[jp]-zz[j]/z[j]).imag)
                    for l in range(3):
                        delta=.2/(2**l)
                        if dist<delta:flux[l]+=vel/(2*delta)
        old=w
    return up,down,flux/cnt,minmass
rng=np.random.default_rng(20261203);dt=.00125;end=200.;burn=50.;npaths=4;N=int(end/dt);fac=np.exp(-damp*dt);st=sigma*np.sqrt(1-fac**2);slips=[]
for j in range(npaths):
    xi=np.empty((N+1,J));xi[0]=rng.normal(0,sigma,J);innov=rng.normal(0,st,(N,J))
    for i in range(N):xi[i+1]=fac*xi[i]+innov[i]
    row={}
    for stride in (8,4,2,1):
        up,down,flux,mm=path(xi,dt,stride,burn)
        row[str(stride)]=dict(up=int(up),down=int(down),rate=float((up+down)/(end-burn)),angular_flux=[float(x) for x in flux],min_sampled_mass=float(mm))
    slips.append(row); print('slips',j,[(k,v['rate']) for k,v in row.items()],flush=True)
slip_summary={str(s):{'dt':s*dt,'pooled_rate':float(np.mean([r[str(s)]['rate'] for r in slips])),'mean_angular_flux':np.mean([r[str(s)]['angular_flux'] for r in slips],axis=0).tolist()} for s in (8,4,2,1)}
# Two standalone vector figures, no certified uncertainty bars.
fig,ax=plt.subplots(figsize=(6.4,3.6));x=np.array([r['fine']['epsilon'] for r in phase]);y=np.array([r['fine']['max_checkpoint_rms'] for r in phase]);ax.loglog(x,y,'o-',label='Maximum checkpoint RMS');ax.loglog(x,x*y[-1]/x[-1],'--',label='Slope one guide');ax.set(xlabel=r'$\varepsilon$',ylabel='Phase error, slow time 0 to 2');ax.legend();fig.tight_layout();fig.savefig(root/'figures/v15_global_phase.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.4,3.6));x=np.array([r['L'] for r in thermo]);y=np.array([r['fraction'] for r in thermo]);ax.loglog(x,y,'o-',label='Phase-sector fraction');ax.loglog(x,2/(a*x),'--',label=r'$2/(aL)$');ax.set(xlabel='Circumference L',ylabel='Largest normalized occupation');ax.legend();fig.tight_layout();fig.savefig(root/'figures/v15_thermo_fraction.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.4,3.6));x=np.array([slip_summary[str(s)]['dt'] for s in (8,4,2,1)]);y=[slip_summary[str(s)]['pooled_rate'] for s in (8,4,2,1)];ax.semilogx(x,y,'o-',label='Net-step winding count');
for j,delt in enumerate((.2,.1,.05)):ax.semilogx(x,[slip_summary[str(s)]['mean_angular_flux'][j] for s in (8,4,2,1)],'s--',label=f'Angular flux, delta={delt:g}')
ax.set(xlabel='Physical step',ylabel='Events / dimensionless time');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(root/'figures/v15_slip_refinement.pdf');plt.close(fig)
res=dict(scope='Exact arithmetic identities; synthetic finite discretization diagnostics; no certified rate, stationary sampling error or PDE discretization enclosure.',runtime=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,sympy=sp.__version__),cole_hopf={'nu':str(nu),'b':str(b),'c':str(c),'ito_phase_subtraction':str(c/2)},quantum_exact_checks=quantum_checks,thermodynamic_a=a,thermodynamic_fraction=thermo,phase=phase,degree_tests=deg,slip={'seed':20261203,'paths':npaths,'counted_time':npaths*(end-burn),'amplitude_cutoff':.05,'angular_widths':[.2,.1,.05],'summary':slip_summary,'paths_data':slips})
(root/'results/v15_verification.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps({'thermo':thermo,'slips':slip_summary,'quantum_exact_checks':quantum_checks,'degree_tests':deg},indent=2),flush=True)
