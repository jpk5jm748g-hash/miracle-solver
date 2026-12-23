"""R3 exact rational certificates and independent floating diagnostics.
Run in the package root. No specialist external solver is emulated here.
External FDTD is separate, documented by GitHub job logs.
"""
from fractions import Fraction as Q
from math import atanh, exp, log, sqrt, pi, tanh, cosh
import json, platform
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq, root
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':sp.__version__}}
# Exact support frontier for R1 closed EP cycle. Positive/negative c segments.
c0,c1=Q(3,5),Q(5,7); A0,A1=1-c0*c0,1-c1*c1
pbest=A1/A0; pminmax=(1+c0)*(1-c1)/((1+c1)*(1-c0))
pother=(c0/c1)**4*pbest
assert pbest==Q(75,98) and pminmax==Q(2,3)
a,b=float(c0),float(c1)
def rates(c,s,beta):
    A=1-c*c; D=1-beta*beta*A
    m=1/(A*sqrt(D))-c*s/A; v=-beta/sqrt(D)
    return np.array([m+v,m-v])
rows=[]; max_det=0.; min_eig=0.
for beta in np.linspace(-1,1,101):
    L=np.array([sum(quad(lambda c:rates(c,s,beta)[i],a,b,epsabs=1e-12)[0] for s in (-1,1)) for i in (0,1)])
    target=2*quad(lambda c:sqrt(1-beta*beta*(1-c*c))/(1-c*c),a,b,epsabs=1e-12)[0]
    assert abs(np.dot([(1+beta)/2,(1-beta)/2],L)-target)<1e-11
    for c in np.linspace(a,b,21):
        for s in (-1,1):
            r1,r2=rates(c,s,beta); m=(r1+r2)/2
            S=np.array([[r1,c*m-s],[c*m-s,r2]])
            max_det=max(max_det,abs(np.linalg.det(S)))
            min_eig=min(min_eig,np.linalg.eigvalsh(S)[0])
    rows.append([float(beta),*np.exp(-L).tolist()])
assert max_det<1e-12 and min_eig>-1e-12
assert abs(rows[-1][1]-float(pbest))<1e-12 and abs(rows[-1][2]-float(pother))<1e-12
out['tracking']={'c_min':str(c0),'c_max':str(c1),'one_priority':str(pbest),'other_at_priority':str(pother),'common':str(pminmax),'max_psd_determinant_residual':max_det,'minimum_computed_psd_eigenvalue':min_eig,'frontier':rows}
fig,ax=plt.subplots(figsize=(5.8,3.8)); x=np.array(rows); ax.plot(x[:,1],x[:,2],lw=2);ax.plot([2/3],[2/3],'o',label='Max-min / geometric mean');ax.plot([float(pbest),float(pother)],[float(pother),float(pbest)],'s',label='Single-ray maxima');ax.set(xlabel=r'$p_1 e^{2\alpha T}$',ylabel=r'$p_2 e^{2\alpha T}$',title='Supported optimal log-survival frontier');ax.grid(alpha=.25);ax.legend(fontsize=8);fig.tight_layout();fig.savefig('r3_tracking.pdf');plt.close(fig)

# Actuator lag: exact variational saturator, numerical integral crosscheck.
act=[]
for T in (.2,1,2,5,10):
    tau=0.4; ang=pi/2; k=1.; A=T-2*tau*tanh(T/(2*tau))
    q=lambda t:ang/A*(1-cosh((t-T/2)/tau)/cosh(T/(2*tau)))
    dq=lambda t:-ang/A*np.sinh((t-T/2)/tau)/tau/cosh(T/(2*tau))
    area=quad(q,0,T,epsabs=1e-12)[0]; E=quad(lambda t:k*(q(t)+tau*dq(t))**2,0,T,epsabs=1e-11)[0]
    exact=k*ang**2/A
    assert abs(area-ang)<1e-10 and abs(E-exact)<1e-9*max(1,exact)
    act.append({'T':T,'energy':exact,'quadrature_energy':E,'area':area})
out['actuator']={'tau':.4,'angle':pi/2,'kappa':1,'tests':act}

# Active pump cost and QFI: symbolic Lyapunov and derivative identities.
d,budget,s=sp.symbols('d b s',positive=True); j=sp.symbols('j',positive=True,real=True); I=sp.I
A=sp.Matrix([[-3,-I*j],[-I*j,1]]); dj=j*j-3
P=sp.Matrix([[j*j/(2*dj),-I*3*j/(2*dj)],[I*3*j/(2*dj),(j*j+6)/(2*dj)]])
assert (A*P+P*A.conjugate().T+sp.diag(0,2)).applyfunc(sp.simplify)==sp.zeros(2)
# b = total number flux B - 3. F/144.
f=(d+4)**2*(budget-9/d)/((d+6)**2*(d*d+24*d+72))
poly=2*budget*d**5+(40*budget-27)*d**4+(192*budget-666)*d**3+(288*budget-4752)*d**2-14256*d-15552
assert sp.simplify(sp.diff(f,d)+(d+4)*poly/(d**2*(d+6)**3*(d*d+24*d+72)**2))==0
x=sp.symbols('x'); shifted=sp.Poly(sp.expand(poly.subs(d,x+9/budget)),x)
assert [sp.sign(co) for co in shifted.all_coeffs()]==[1,1,1,1,-1,-1]
B_ep=Q(3)+Q(3917,58); assert sp.simplify(poly.subs({d:1,budget:sp.Rational(3917,58)}))==0
active=[]; margin=.2; d_st=2*margin-margin**2
for B in (10.,20.,40.,float(B_ep),100.,200.,1000.):
    b=B-3
    p=lambda z:2*b*z**5+(40*b-27)*z**4+(192*b-666)*z**3+(288*b-4752)*z**2-14256*z-15552
    hi=max(2.,9/b+1)
    while p(hi)<0:hi*=2
    d0=brentq(p,9/b,hi,xtol=1e-13); z=max(d0,d_st); n=12*(z+3)/z**2
    phi=(b-9/z)/(1+n); F=144*(z+4)**2*phi/(z*z*(z*z+24*z+72))
    pump=3+9/z+n*phi
    assert abs(phi+pump-B)<1e-9 and phi>=0
    active.append({'total_flux':B,'d_root':d0,'d_opt':z,'j_opt':sqrt(z+3),'input_flux':phi,'pump_flux':pump,'FI_rate':F})
assert abs(active[3]['d_opt']-1)<1e-12
out['active']={'B_EP':str(B_ep),'stability_margin':margin,'shifted_polynomial_coefficients':[str(sp.factor(c)) for c in shifted.all_coeffs()],'tests':active}
fig,axs=plt.subplots(1,2,figsize=(9,3.4)); BB=np.geomspace(4,500,150); ds=[]; F=[]
for B in BB:
    b=B-3; p=lambda z:2*b*z**5+(40*b-27)*z**4+(192*b-666)*z**3+(288*b-4752)*z**2-14256*z-15552
    hi=max(2.,9/b+1)
    while p(hi)<0:hi*=2
    z=max(brentq(p,9/b,hi),d_st);ds.append(z); F.append(144*(z+4)**2*(b-9/z)/((z+6)**2*(z*z+24*z+72)))
axs[0].loglog(BB,ds);axs[0].axhline(1,ls='--',color='gray',label='EP');axs[0].axvline(float(B_ep),ls=':',color='gray');axs[0].set(xlabel='Total number flux B',ylabel='Optimal d = j² - 3');axs[0].legend(fontsize=8);axs[1].loglog(BB,F);axs[1].set(xlabel='Total number flux B',ylabel='Optimal QFI rate');[ax.grid(alpha=.25) for ax in axs];fig.tight_layout();fig.savefig('r3_pump.pdf');plt.close(fig)

# Riesz cluster robustness: exact rational constants.
R=Q(3); M=Q(7,10); eps=Q(1,125); eta=M*M*eps/(1-M*eps)
Derr=6*R**3*eta; Nerr=4*R**2*eta
assert M*eps<1 and Derr<Q(16,25) and Nerr<1
out['riesz_certificate']={'epsilon':str(eps),'M':str(M),'R':str(R),'resolvent_error':str(eta),'D_error_bound':str(Derr),'D_error_float':float(Derr),'D_boundary_margin':.64,'traceless_error_bound':str(Nerr),'traceless_error_float':float(Nerr)}
# 4-mode arbitrary bounded perturbations. Root solving is diagnostic only.
rng=np.random.default_rng(20261201); diagnostics=[]
for k in range(16):
    E=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));E*=float(eps)/np.linalg.norm(E,2)
    def discr(z):
        delta,sg=z; g=1+sg; B=np.array([[delta-1j,g,0,0],[g,-delta+1j,0,0],[0,0,8,0],[0,0,0,-8]],complex)+E
        eig=np.linalg.eigvals(B);ev=eig[abs(eig)<3];assert len(ev)==2
        D=(ev[0]-ev[1])**2/4
        return [D.real,D.imag]
    rr=root(discr,[0,0],tol=1e-10); assert np.linalg.norm(discr(rr.x))<1e-10 and np.linalg.norm(rr.x)<.4
    diagnostics.append({'delta':float(rr.x[0]),'coupling_offset':float(rr.x[1]),'discriminant_residual':float(np.linalg.norm(discr(rr.x)))})
out['riesz_diagnostic_roots']=diagnostics
# Ideal TEM trim envelope (not manufacturing data).
u=.005; out['ring_trim']={'individual_log_amplitude_loss_tolerance':u,'coupler_power_percent':[100*tanh(.04-u)**2,100*tanh(.04+u)**2], 'phase_index_assumed':2., 'phase_trim_rad':pi,'radius_error_limit_nm':1550/(4*pi*2)}
# Loss-limited NOON and product examples, normalized generator spectral width 1.
eta_loss=.9; out['loss_qfi']=[{'N':N,'NOON':eta_loss**N*N*N,'product':eta_loss*N,'upper':min(N*N,N*eta_loss/(1-eta_loss))} for N in [1,2,5,10,20,50,100]]
with open('r3_results.json','w') as f:json.dump(out,f,indent=2)
print(json.dumps({k:v for k,v in out.items() if k not in ('tracking','riesz_diagnostic_roots')},indent=2))
print('tracking exact:',pbest,pother,pminmax,'PSD residual',max_det)
print('PASS: local rational and symbolic checks; quadrature and root solves diagnostic only')
