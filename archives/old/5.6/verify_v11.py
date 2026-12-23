"""V11 local checks: exact rational certificate and symbolic identities.
All external bath data are unspecified. No external solver or measurements.
"""
import json, math
from pathlib import Path
import sympy as s
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
R=s.Rational; I=s.eye(6)
def pd(A):
 assert A==A.T
 return all(A[:i,:i].det()>0 for i in range(1,A.rows+1))
def atan_bounds(q,n):
 a=sum((-1)**k*R(1,(2*k+1)*q**(2*k+1)) for k in range(n));b=a+(-1)**n*R(1,(2*n+1)*q**(2*n+1));return min(a,b),max(a,b)
a,b=atan_bounds(5,25);c,d=atan_bounds(239,8)
p=R(3141592653589793,10**15);dp=R(1,10**15)
assert p<16*a-4*d<16*b-4*c<p+dp
alpha=R(18,100); C=R(67,5); K=R(25)
old=json.loads((root/'results/v9_verification.json').read_text())
for rec in old['low_mode_certificate']:
 j=rec['j']; P=s.Matrix(rec['P_integer_numerators_1e9'])/10**9;k=p*j/8;cv=15*p*k/16;delta=k*k/10
 re=s.Matrix([[-delta,k*k/2,R(1,2)],[-k*k/2-R(14,5),-delta,-R(9,20)],[-R(14,5),0,-R(12,5)]])
 im=s.diag(-cv,-cv,0);A=re.row_join(-im).col_join(im.row_join(re))+alpha*I
 assert pd(P-R(26,25)*I) and pd(46*I-P)
 assert pd(-A.T*P-P*A-R(1,1000)*I)
 assert 2*46*120*dp<R(1,1000)
assert 4*46/R(26,25)<C*C
assert R(1,10)*(R(15,8)*R(157,50))**2-R(8911,3000)>alpha
assert R(2)+R(14,3)<C and 76<C*C and R(1,5)>alpha
r=R(1,1000);beta=(1+r)/(1-5*r)
F=1+R(41,10)*beta; G=1+beta
# f <= (4.2+1.4r)a^2+.7ab, n <= 1.4a^2+(2.8+1.4r)ab.
A=F*(R(21,5)+R(7,5)*r)+G*R(7,5)
B=F*R(7,10)+G*(R(14,5)+R(7,5)*r)
assert 0<B<A<K and alpha/(C*K)<r
A_joint,B_joint=A,B
radius=alpha/(C*C*K)
# Edge Lie algebra using matrix commutator; sign irrelevant to generated span.
c,d=s.symbols('c d',complex=True);E=s.Matrix([[0,c],[d,0]]);T=s.diag(s.I,0);Z=s.diag(1,-1)
comm=lambda A,B:A*B-B*A
assert s.simplify(comm(E,comm(T,E))+2*s.I*c*d*Z)==s.zeros(2)
assert comm(Z,E)==s.Matrix([[0,2*c],[-2*d,0]])
# Projective threshold benchmark: real cosine profile V1=cos(2pi x/L), sigma=0.1, damping=1.
L=16.;kap=.1;D=.5;v=15*np.pi/16;Rr=g=gamma=gammaR=1.;gr=.45;k1=2*np.pi/L;k=k1
sigma=.1;damping=1.;amax=1.;nmax=(gamma+amax)/Rr;M=L*(gamma+amax)*gammaR/Rr/min(gamma,gammaR)
b0=np.hypot(Rr/2,gr);Vnorm=sigma;linear=abs(complex(-kap*k*k,-D*k*k-v*k))
Cgap=(linear+2*damping+3*Vnorm)/(k1*np.sqrt(2*kap))+2*b0*np.sqrt(nmax/Rr)+4*g*M/np.sqrt(24*kap)
delta=sigma*.5*np.exp(-.5);rootgap=(2*delta/(np.sqrt(Cgap*Cgap+4*delta)+Cgap))**2
assert rootgap>0
# Nonlinear modulation symbolic identities.
U,B,Q,S,ka,dd,rr,gg,ggR,rho,Gam,gam=s.symbols('U B Q S kap D R g gr rho Gamma gamma',real=True,positive=True)
bstar=2*(ka*Q**2+dd*S)/rr; ustar=-Gam*bstar/(2*gam*rho)
nu=ka+2*dd*(Gam*gg/gam-ggR)/rr; lam=-2*dd+4*ka*(Gam*gg/gam-ggR)/rr
assert s.expand(-ka*Q**2-dd*S+rr*bstar/2)==0
assert s.expand(-Gam*bstar-2*gam*rho*ustar)==0
assert s.expand(ka*S-dd*Q**2-2*gg*rho*ustar-ggR*bstar-nu*S-lam*Q**2/2)==0
# A nondegenerate two-transition secularization example, exact matrix comparison.
F01=s.zeros(3);F01[0,1]=1;F12=s.zeros(3);F12[1,2]=1;Aop=F01+F12
rho_test=s.zeros(3);rho_test[1,2]=1
adj=lambda M:M.conjugate().T
diss=lambda A,X:A*X*adj(A)-(adj(A)*A*X+X*adj(A)*A)/2
assert (diss(Aop,rho_test)-diss(F01,rho_test)-diss(F12,rho_test))[0,1]==1
# Exact localized conversion on a total-number capped two-field/one-counter sector.
bas=[(n1,n2,nr) for n1 in range(4) for n2 in range(4-n1) for nr in range(4-n1-n2)]
ind={q:i for i,q in enumerate(bas)}; dim=len(bas); aa=[]
for j in range(3):
 mat=s.zeros(dim)
 for col,q in enumerate(bas):
  if q[j]:
   r0=list(q);r0[j]-=1;mat[ind[tuple(r0)],col]=s.sqrt(q[j])
 aa.append(mat)
fann=R(3,5)*aa[0]-s.I*R(4,5)*aa[1]; Vn=adj(aa[2])*aa[2]; Nn=adj(aa[0])*aa[0]+adj(aa[1])*aa[1];Cn=adj(fann)*aa[2]
assert s.simplify(adj(Cn)*Cn-Vn*(s.eye(dim)+adj(fann)*fann))==s.zeros(dim)
assert s.simplify(comm(Nn,Cn)-Cn)==s.zeros(dim)
assert s.simplify(comm(Nn+Vn,Cn))==s.zeros(dim)
H0=s.Matrix([[0,R(1,2)],[-R(14,5),-R(12,5)]])
a0,b0,c0=s.symbols('a0 b0 c0');PP=s.Matrix([[a0,b0],[b0,c0]])
PP=PP.subs(s.solve(list(H0.T*PP+PP*H0+s.eye(2)),[a0,b0,c0]));assert pd(PP)
# Finite polar Galerkin deterministic regression: smooth two-mode slow phase, same finite projection.
# De-aliased collocation (N=64) and retained modes |j|<=3. Not stochastic evidence.
N=64;m=3; x=2*np.pi*np.arange(N)/N; kgrid=np.fft.fftfreq(N,1/N);mask=(abs(kgrid)<=m)
def proj(x):return np.fft.ifft(np.fft.fft(x)*mask).real
def dx(x):return np.fft.ifft(1j*kgrid*np.fft.fft(x)*mask).real
def dxx(x):return np.fft.ifft(-kgrid*kgrid*np.fft.fft(x)*mask).real
th0=.15*np.cos(x)+.10*np.sin(2*x);rho0=1.4;G0=2.4; v=15*np.pi/16

def eq(theta):
 b=2*proj(.1*dx(theta)**2+.5*dxx(theta));return -G0*b/(2*rho0),b

def rhs_lim(t,theta):return proj(2.05*dxx(theta)-.11*dx(theta)**2)
T=.5;lim=solve_ivp(rhs_lim,(0,T),th0,rtol=1e-10,atol=1e-12,method='DOP853').y[:,-1]
errs={}
for eps in [.2,.1,.05,.025]:
 u0,b0=eq(th0)
 def rhs(t,y):
  th,u,b=y.reshape(3,N);tx=dx(th);ux=dx(u);txx=dxx(th);uxx=dxx(u);em=np.expm1(2*eps**2*u)
  ut=(.1*eps**2*uxx+.1*eps**4*ux**2-.1*tx**2-.5*txx-eps**2*ux*tx+b/2)/eps**2
  bt=(v*eps*dx(b)-G0*b-rho0*em/eps**2-rho0*b*em)/eps**2
  tt=.1*txx-.5*tx**2+eps**2*(.5*uxx+.2*ux*tx)+.5*eps**4*ux**2-rho0*em/eps**2-.45*b
  return np.r_[proj(tt),proj(ut),proj(bt)]
 # Stiffness but small finite calculation; explicit DOP853 is enough here.
 sol=solve_ivp(rhs,(0,T),np.r_[th0,u0,b0],rtol=2e-9,atol=2e-11,method='DOP853')
 assert sol.success
 errs[str(eps)]=float(np.sqrt(np.mean((sol.y[:N,-1]-lim)**2)))
plt.figure(figsize=(6,3.5));e=np.array([float(q) for q in errs]); y=np.array(list(errs.values()));plt.loglog(e,y,'o-',label='Finite polar Galerkin regression');plt.loglog(e,y[-1]*e/e[-1],'--',label='First-order guide');plt.xlabel('Scale parameter');plt.ylabel('Final phase RMS error');plt.legend(fontsize=8);plt.tight_layout();plt.savefig(root/'figures/v11_nonlinear_phase.pdf');plt.close()
res={'scope':'Rational all-mode radius and symbolic checks; floating gap illustration and deterministic finite projected polar regression only.', 'C':str(C),'alpha':str(alpha),'K':str(K),'joint_nonlinear_A':str(A_joint),'joint_nonlinear_B':str(B_joint),'radius':str(radius),'radius_float':float(radius),'improvement_over_V10':float(radius*39200),'cosine_example':{'delta':float(delta),'C_gap':float(Cgap),'necessary_excess_gain_lower_bound':float(rootgap),'a_max':amax,'noise_sd':sigma},'finite_polar_Galerkin_RMS':errs,'localized_conversion_exact_dimension':dim,'fast_Lyapunov_matrix':[[str(PP[i,j]) for j in range(2)] for i in range(2)]}
(root/'results/v11_verification.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
