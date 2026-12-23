#!/usr/bin/env python3
"""V6 analytic identity checks; dimensionless synthetic examples, not graphene data.
The proofs in the paper are independent of floating-point quadrature.
"""
from pathlib import Path
import math, json
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import iv,kv
from numpy.polynomial import Polynomial as Poly
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent

# Noncollinear two-particle ellipse shell: p+(P-p), s=1, v_F=1.
# The weight below is the Jacobian of the (s,theta) map.
th=np.arange(256)*2*np.pi/256
seps=np.geomspace(1e-8,1,60)
shell_J=[]; shell_response=[]; shell_envelope=[]; max_delta_fraction=0.
for d in seps:
    P=1-d; ell=np.sqrt(1-P*P)
    wt=(1-P*P*np.cos(th)**2)/(4*ell)
    J=math.pi*(2-P*P)/(4*ell)
    assert abs(np.mean(wt)*2*np.pi/J-1)<1e-13
    pts=np.array([P/2+np.cos(th)/2,ell*np.sin(th)/2]).T
    ps=np.array([P,0])-pts
    assert np.max(np.abs(np.linalg.norm(pts,axis=1)+np.linalg.norm(ps,axis=1)-1))<1e-13
    shells=[]
    for angle in [0.,0.3,np.pi/4,1.2]:
        c,s=np.cos(angle),np.sin(angle)
        rot=np.array([[c,-s],[s,c]])
        def X(p):
            p=p@rot.T
            norm=np.linalg.norm(p,axis=1)
            return np.divide(p[:,0]*p[:,1],norm,out=np.zeros_like(norm),where=norm>0)
        v=X(pts)+X(ps)
        dif=v[:,None]-v[None,:]
        max_delta_fraction=max(max_delta_fraction,float(np.max(dif**2)/(32*d)))
        assert np.max(dif**2)<=32*d+1e-14
        assert np.max(dif**2)<=4*d*d+1e-14
        # weighted mean square over two shell angles, multiplied by J^2
        f=wt/np.sum(wt)
        integral=J*J*float(f@((dif**2)@f))
        assert integral<=8*np.pi**2+1e-10
        assert integral<=J*J*4*d*d+1e-10
        shells.append(integral)
    shell_J.append(J*J);shell_response.append(max(shells));shell_envelope.append(J*J*4*d*d)
# Exact symbolic verification of ellipse Jacobian and moment integral.
s,P,c=sp.symbols('s P c', positive=True)
assert sp.simplify(sp.diff(sp.pi*s*sp.sqrt(s*s-P*P)/4,s)-sp.pi*(2*s*s-P*P)/(4*sp.sqrt(s*s-P*P)))==0
assert sp.integrate(s**6*sp.exp(-c*s),(s,0,sp.oo))==720/c**7
t=sp.symbols('t');assert sp.integrate(t*(2-t*t)**2*(1-t)/(1+t),(t,0,1))==sp.Rational(26,15)-2*sp.log(2)

# Dual flux certificate on the exact prior 12-state network.
M=6; x=sp.Matrix([sp.Rational(1,2),1,sp.Rational(1,2),-sp.Rational(1,2),-1,-sp.Rational(1,2)])
S=sp.zeros(M,2*M); W=sp.diag(*range(1,M+1)); Pmat=sp.zeros(2*M,M)
for j in range(M):
    S[j,2*j]=S[j,2*j+1]=1
    k=(j+1)%M;S[j,2*k]=S[j,2*k+1]=-1
    Pmat[2*j,j]=Pmat[2*j+1,j]=1
L=S.T*W*S; Lp=(Pmat.T*L*Pmat)/2
h=Pmat*(Lp+sp.ones(M)/M).inv()*x;X=Pmat*x
j=W*S*h
assert S.T*j==X
flux_norm=sp.factor(j.dot(W.inv()*j));primal=sp.factor(X.dot(h))
assert flux_norm==primal==sp.Rational(71,72)

# A three-state abstract kinetic generator with one conserved mode.
L=np.diag([0.,2.,3.]);V=np.array([[0.,.6,0.],[.6,0.,.4],[0.,.4,0.]])
Q=L[1:,1:];VQ=V[1:,1:];b=V[1:,0];g=2.;v=1.
assert np.linalg.norm(V,2)<=v
nu=float(b@np.linalg.solve(Q,b));assert abs(nu-.18)<1e-15
ks=np.geomspace(1e-3,.8,70);errors=[];ceilings=[];schurerr=[]
for k in ks:
    z=k*k
    mem=b@np.linalg.solve(Q+z*np.eye(2)+1j*k*VQ,b)
    G=np.linalg.inv(L+z*np.eye(3)+1j*k*V)[0,0]
    assert abs(mem.imag)<1e-15 and mem.real>0
    schurerr.append(abs(G*(z+k*k*mem)-1))
    E=float(b@b)*(z/(g*(g+z))+k*k*v*v/(g+z)**3)
    assert abs(mem-nu)<=E+1e-14
    err=abs(k*k*G-1/(1+nu));ceil=E/(1+nu)
    assert err<=ceil+1e-14
    errors.append(float(err));ceilings.append(ceil)

# Kinetic contact angular identity (isotropic radial measure cancels).
num=quad(lambda t:np.cos(t)*np.sin(t)**2,-np.pi/2,np.pi/2)[0]
den=quad(lambda t:np.sin(t)**2,0,2*np.pi)[0]
assert abs(num/den-2/(3*np.pi))<1e-15
rho_factor=num/den

# Annulus, six test integrals. No measured derivative or endpoint value.
R=3.;ptrue=np.array([1.,1.,2.,2.]);A,D,La,Lb=ptrue;k=math.sqrt(A/D)
mat=[];rhs=[]
for r,sgn,lam in [(1.,-1.,La),(R,1.,Lb)]:
    mat.append([sgn*D*(k*iv(0,k*r)-2*iv(1,k*r)/r)+lam*iv(1,k*r),
                sgn*D*(-k*kv(0,k*r)-2*kv(1,k*r)/r)+lam*kv(1,k*r)])
    rhs.append(2*sgn*D/(A*r*r)-lam/(A*r))
c1,c2=np.linalg.solve(mat,rhs)
def Y(x):return 1/(A*x)+c1*iv(1,k*x)+c2*kv(1,k*x)
t=Poly([-1/(R-1),1/(R-1)]);one=Poly([1.]);chi=t*t*(one-t)**2
hs=[chi,chi*(2*t-1),2*t**3-3*t*t+1,t**3-2*t*t+t,-2*t**3+3*t*t,t**3-t*t]
def op(h,x):return -h.deriv(2)(x)-h.deriv()(x)/x+h(x)/x**2
def strain(h,x):return h.deriv()(x)-h(x)/x
def integ(f):return quad(f,1,R,epsabs=1e-12,epsrel=1e-12,points=[2.])[0]
# Normalize each test to unit graph norm, so K0=sqrt(6).
hs=[h/math.sqrt(integ(lambda x,h=h:x*(h(x)**2+op(h,x)**2))) for h in hs]
K0=math.sqrt(sum(integ(lambda x,h=h:x*(h(x)**2+op(h,x)**2)) for h in hs))
assert abs(K0-math.sqrt(6))<1e-12
def N(y):
    return np.array([[integ(lambda x:x*y(x)*h(x)),integ(lambda x:x*y(x)*op(h,x)),
                     -strain(h,1),R*strain(h,R),h(1),R*h(R)] for h in hs])
B=np.array([integ(h) for h in hs]);N0=N(Y)
qtrue=np.array([A,D,D*Y(1),D*Y(R),La*Y(1),Lb*Y(R)])
assert np.max(abs(N0@qtrue-B))<1e-12
qrec=np.linalg.solve(N0,B);sigma0=float(np.linalg.svd(N0,compute_uv=False)[-1])
assert np.max(abs(qrec-qtrue))<1e-10
# Step perturbation with exact weighted L2 norm 1: no H1 bound exists.
def step(x):return (.5 if x<2. else -.5)
assert abs(integ(lambda x:x*step(x)**2)-1)<1e-14

def reconstruct(eps,delta=0.):
    Nm=N(lambda x:Y(x)+eps*step(x));smin=float(np.linalg.svd(Nm,compute_uv=False)[-1]);qhat=np.linalg.solve(Nm,B)
    assert np.linalg.norm(Nm-N0,2)<=K0*eps+1e-12
    E=(K0*eps*np.linalg.norm(qhat)+delta)/(smin-K0*eps)
    assert smin>K0*eps and np.linalg.norm(qhat-qtrue)<=E+1e-12
    low=qhat-E;high=qhat+E
    assert np.min(low[[1,2,3]])>0
    intervals=[]
    for i in range(2):
        l=low[1]*max(0,low[4+i])/high[2+i];u=high[1]*high[4+i]/low[2+i]
        assert l<=ptrue[2+i]<=u
        intervals.append([float(l),float(u)])
    return dict(epsilon=eps,delta=delta,sigma=smin,estimate=qhat.tolist(),error=float(np.linalg.norm(qhat-qtrue)),ceiling=float(E),friction_intervals=intervals)
# Choose an error range where the certificate and ratio denominators are valid.
epss=np.geomspace(1e-9,min(1e-5,sigma0*1e-3),40)
scans=[reconstruct(float(eps)) for eps in epss]
ref=reconstruct(1e-6)
# Exact Gaussian twisted phase multiplier check, phase-only truncation.
assert math.exp(-.3*(.5**2))==math.exp(-.3/4)

# Three complementary panels, each a separate identity, all synthetic.
plt.rcParams.update({'font.size':9})
fig,ax=plt.subplots(1,3,figsize=(11.1,3.4),constrained_layout=True)
ax[0].loglog(seps,shell_J,label=r'$J^2$ (phase space)')
ax[0].loglog(seps,shell_response,label=r'$J^2\langle|\Delta X|^2\rangle$')
ax[0].loglog(seps,shell_envelope,ls='--',label='Analytic envelope')
ax[0].set(xlabel=r'$s-P$ ($s=1$)',ylabel='Dimensionless shell factor',title='Shear cancellation');ax[0].legend(fontsize=7)
ax[1].loglog(ks,errors,label='Actual error');ax[1].loglog(ks,ceilings,'--',label='Proved ceiling')
ax[1].set(xlabel=r'$k$ ($z=k^2$)',ylabel='Scaled response error',title='Transverse diffusion');ax[1].legend(fontsize=7)
ax[2].loglog(epss,[i['error'] for i in scans],label='Actual error');ax[2].loglog(epss,[i['ceiling'] for i in scans],'--',label='Proved ceiling')
ax[2].set(xlabel=r'Assigned $L^2$ error',ylabel='Six-vector error',title='Derivative-free inverse');ax[2].legend(fontsize=7)
for a in ax:a.grid(alpha=.18)
fig.savefig(OUT/'figure_interfaces_v6.pdf',bbox_inches='tight');plt.close(fig)
result={'scope':'synthetic identity checks; floating-point checks except exact rational dual flux and symbolic shell identities',
        'shell':{'s':1,'shell_cases':len(seps)*4,'max_delta_squared_fraction_of_bound':max_delta_fraction,'smallest_gap':float(seps[0]),'J_squared_at_smallest_gap':shell_J[0],'shear_weighted_shell_at_smallest_gap':shell_response[0]},
        'dual_flux':{'exact_norm_squared':str(flux_norm),'exact_event_flux_weighted_coordinates':[str(v) for v in j]},
        'transverse':{'nu':nu,'max_schur_relative_error':float(max(schurerr)),'sample_count':len(ks),'k_min':float(ks[0]),'k_max':float(ks[-1]),'max_scaled_error':max(errors),'max_proved_ceiling':max(ceilings)},
        'contact':{'lambda_over_c_rho_vF':rho_factor},
        'six_moment':{'true_q':qtrue.tolist(),'K0':K0,'exact_data_sigma':sigma0,'reference':ref,'scan':scans},'checks':'PASS'}
(OUT/'interfaces_v6.json').write_text(json.dumps(result,indent=2))
# A generated manuscript table, using rounded numerical illustrations only.
(OUT/'v6_results.tex').write_text(r'''\begin{table}[htbp]
\centering\small
\caption{V6 synthetic checks and exact discrete flux result. The assigned $L^2$ perturbation is a step function, with no $H^1$ norm. Values printed as decimals are numerical illustrations of the proved bounds.}
\begin{tabular}{@{}lr@{}}\toprule
Quantity & Value \\\midrule
Exact V2 dual event-flux squared norm & $71/72$ \\
Largest sampled $|\Delta X|^2$ / analytic bound & '''+f'{max_delta_fraction:.6g}'+r''' \\
Projected diffusion coefficient (three-state model) & '''+f'{nu:.6f}'+r''' \\
Maximum relative Schur identity error & $'''+f'{max(schurerr):.3e}'.replace('e-','\\times10^{-')+r'''}$ \\
Half-range coefficient $\lambda_{\rm kin}/(c\rho_m v_F)$ & '''+f'{rho_factor:.9f}'+r''' \\
Six-moment graph-norm constant & $\sqrt{6}$ \\
Exact-data numerical minimum singular value & '''+f'{sigma0:.8f}'+r''' \\
Assigned weighted $L^2$ error & $10^{-6}$ \\
Observed six-vector error & '''+f'{ref["error"]:.8g}'+r''' \\
Conditional six-vector error ceiling & '''+f'{ref["ceiling"]:.8g}'+r''' \\
Inner friction interval & ['''+f'{ref["friction_intervals"][0][0]:.6f}, {ref["friction_intervals"][0][1]:.6f}'+r'''] \\
Outer friction interval & ['''+f'{ref["friction_intervals"][1][0]:.6f}, {ref["friction_intervals"][1][1]:.6f}'+r'''] \\\bottomrule
\end{tabular}\label{tab:v6results}
\end{table}
''')
print(json.dumps({k:v for k,v in result.items() if k!='six_moment'},indent=2))
print('six moment reference',ref,'sigma0',sigma0,'K0',K0)
