"""V9: rational all-mode metric certificate and independent model checks.
Only rational assertions certify stability; simulations/sums are floating checks.
"""
import json, math
from pathlib import Path
import numpy as np
import sympy as s
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
R=s.Rational
I=s.eye(6)
def pd(A):
    assert A==A.T
    return all(A[:i,:i].det()>0 for i in range(1,A.rows+1))
def atan_bounds(q,n):
    a=sum((-1)**k*R(1,(2*k+1)*q**(2*k+1)) for k in range(n));b=a+(-1)**n*R(1,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)
a,b=atan_bounds(5,25);c,d=atan_bounds(239,8)
p=R(3141592653589793,10**15);dp=R(1,10**15)
assert p<16*a-4*d<16*b-4*c<p+dp
alpha=R(17,100); C=R(14); K=R(56)
cert=[]
for j in range(1,15):
    k=p*j/8;c=15*p*k/16;delta=k*k/10
    re=s.Matrix([[-delta,k*k/2,R(1,2)],[-k*k/2-R(14,5),-delta,-R(9,20)],[-R(14,5),0,-R(12,5)]])
    im=s.diag(-c,-c,0)
    A=re.row_join(-im).col_join(im.row_join(re))+alpha*I
    M=np.array(re,dtype=float)+1j*np.array(im,dtype=float)
    ev,V=np.linalg.eig(M);W=np.linalg.inv(V);H=W.conj().T@W;H*=1.05/np.linalg.eigvalsh(H)[0]
    P0=np.block([[H.real,-H.imag],[H.imag,H.real]])
    P=s.Matrix([[R(int(round(P0[i,j]*10**9)),10**9) for j in range(6)] for i in range(6)])
    assert pd(P-I) and pd(49*I-P)
    # j<=14: every matrix-entry derivative w.r.t. pi is < 20 on [3,4].
    assert pd(-A.T*P-P*A-R(1,1000)*I)
    assert 2*49*120*dp<R(1,1000)
    cert.append({'j':j,'P_integer_numerators_1e9':[[int(P[i,k]*10**9) for k in range(6)] for i in range(6)],'spectral_abscissa_float':float(ev.real.max()),'metric_condition_float':float(np.linalg.cond(P0))})
# high modes j>=15: V3 normalized Bogoliubov weighted max norm
assert R(1,10)*(R(15,8)*R(157,50))**2-R(8911,3000)>alpha
assert R(2)+R(14,3)<C
# stable zero mode: exact two-eigenvector Gram bounds, norm conversion sqrt(2).
V=s.Matrix([[1,1],[R(19,10),R(11,10)],[-2,-R(14,5)]])
A0=s.Matrix([[0,0,R(1,2)],[-R(14,5),0,-R(9,20)],[-R(14,5),0,-R(12,5)]])
assert A0*V==V*s.diag(-1,-R(7,5))
assert pd(V.T*V-R(1,2)*s.eye(2)) and pd(19*s.eye(2)-V.T*V)
assert 2*19/R(1,2)<C*C
r0=R(1,1000); assert 6*(1+10*r0)*(R(91,10)+R(14,5)*r0)<K
assert alpha/(C*K)<r0
radius=alpha/(C*C*K);ratio=radius*12288000
# Exact multiscale coefficient check and cancellation.
D,kap,g,gr,Gamma,gamma,rr,rho,U,Vv=s.symbols('D kap g gr Gamma gamma R rho U V',positive=True)
bb=2*(kap*U**2+D*Vv)/rr;aa=-Gamma*bb/(2*gamma*rho)
nu=kap+2*D*(Gamma*g/gamma-gr)/rr; lam=-2*D+4*kap*(Gamma*g/gamma-gr)/rr
assert s.expand(-kap*U**2-D*Vv+rr*bb/2)==0
assert s.expand(-Gamma*bb-2*gamma*rho*aa)==0
assert s.expand(kap*Vv-D*U**2-2*g*rho*aa-gr*bb-nu*Vv-lam*U**2/2)==0
subs={D:R(1,2),kap:R(1,10),g:1,gr:R(9,20),Gamma:R(12,5),gamma:1,rr:1}
assert nu.subs(subs)==R(41,20) and lam.subs(subs)==-R(11,50)
# Burgers quadratic drift: exact energy and divergence in real sine/cos modes,
# using Laurent polynomials and complex conjugate coefficients, for cutoff 4.
M=4;a=s.symbols('a1:5',real=True);b=s.symbols('b1:5',real=True)
u={j:a[j-1]+s.I*b[j-1] for j in range(1,M+1)};u.update({-j:s.conjugate(u[j]) for j in range(1,M+1)})
B={j:s.expand(s.I*j*sum(u[l]*u[j-l] for l in u if j-l in u)) for j in range(1,M+1)}
assert s.expand(sum(s.re(s.conjugate(u[j])*B[j]) for j in B))==0
assert s.expand(sum(s.diff(s.re(B[j]),a[j-1])+s.diff(s.im(B[j]),b[j-1]) for j in B))==0
# Exact finite ring coherence and convergence of Fourier sums.
L=16.; A=.2; nu0=2.05; xs=np.linspace(0,L,201); exact=np.exp(-A/(2*nu0)*xs*(1-xs/L))
curves={};err={}
for m in [8,32,128,512]:
    k=2*np.pi*np.arange(1,m+1)/L
    v=2*A/(nu0*L)*np.sum((1-np.cos(k[:,None]*xs[None,:]))/k[:,None]**2,axis=0)
    y=np.exp(-v);curves[m]=y;err[str(m)]=float(np.max(abs(y-exact)))
    assert err[str(m)]<=A*L/(nu0*np.pi**2*m)+1e-14
plt.figure(figsize=(6,3.5));plt.plot(xs,exact,label='Infinite cutoff (exact)',lw=2);plt.plot(xs,curves[8],ls='--',label='8 positive modes');plt.plot(xs,curves[32],ls=':',label='32 positive modes');plt.xlabel('Ring separation');plt.ylabel('Phase-only spatial coherence');plt.legend(fontsize=8);plt.tight_layout();plt.savefig(root/'figures/v9_burgers_coherence.pdf');plt.close()
# Fixed-density free quantum ring: finite trace-norm tails, divergent kinetic energy.
L=16.; gamma=1.; gain=.4;kap=.1;D=.5; Mbig=50000
m=np.arange(1,Mbig+1);k=2*np.pi*m/L;loss=gamma+2*kap*k*k
r=gain/loss;n=r/(1-r)
Ntot=gain/(gamma-gain)+2*np.cumsum(n);Etot=2*np.cumsum(D*k*k*n)
quant={}
for cut in [8,32,128,512]:
    tail=2*np.sum(r[cut:]); bound=gain*L*L/(4*kap*np.pi*np.pi*cut)
    assert tail<=bound
    quant[str(cut)]={'expected_total_particles':float(Ntot[cut-1]),'kinetic_energy':float(Etot[cut-1]),'tail_union_bound':float(bound)}
plt.figure(figsize=(6,3.5));plt.loglog(m[:4096],Etot[:4096],label='Cutoff kinetic energy');plt.loglog(m[:4096],Ntot[:4096],label='Mean total number');plt.xlabel('Positive momentum cutoff');plt.ylabel('Dimensionless value');plt.legend(fontsize=8);plt.tight_layout();plt.savefig(root/'figures/v9_quantum_uv.pdf');plt.close()
# Constructive phase controls starting from a field with zeros (selected 16-site sector).
J=16;h=1.;q=15*np.pi/16;rho0=1.4;Ppump=2.4
# covariant coherent Laplacian, centered filter; sign of carrier gauge consistent with V3
z=np.zeros(J,complex);z[0]=np.sqrt(rho0);n=np.ones(J); t=0.
def rhs(t,y,Vpot):
    z=y[:J]+1j*y[J:2*J];n=y[2*J:];lap=np.roll(z,-1)+np.roll(z,1)-2*z;lapq=np.exp(1j*q)*np.roll(z,-1)+np.exp(-1j*q)*np.roll(z,1)-2*z
    dz=.1*lap+.5j*lapq+(.5*(n-1)-1j*(abs(z)**2+.45*n+Vpot))*z
    return np.r_[dz.real,dz.imag,2.4-(1+abs(z)**2)*n]
def evolve(z,n,dt,Vpot):
    out=solve_ivp(lambda t,y:rhs(t,y,Vpot),(0,dt),np.r_[z.real,z.imag,n],rtol=1e-11,atol=1e-14,method='DOP853').y[:,-1]
    return out[:J]+1j*out[J:2*J],out[2*J:]
def winding(z):
    return float(np.sum(np.angle(np.roll(z,-1)*np.conj(z)))/(2*np.pi))
z,n=evolve(z,n,2.,np.zeros(J));assert np.min(abs(z))>1e-10
wmin=float(np.min(abs(z))); targets=[]
for w in [0,1,0,1]:
    target=2*np.pi*w*np.arange(J)/J; phase=np.angle(np.exp(1j*(target-np.angle(z))));dt=1e-5*wmin
    z,n=evolve(z,n,dt,-phase/dt);actual=winding(z);assert abs(actual-w)<1e-8
    targets.append({'target':w,'winding':actual,'min_vertex_modulus':float(np.min(abs(z)))})
result={'scope':'Rational metric certificate; other numerical checks are floating synthetic checks, not slip-rate measurement.', 'alpha':str(alpha),'C':str(C),'K':str(K),'initial_radius':str(radius),'initial_radius_float':float(radius),'improvement_over_V8':float(ratio),'low_mode_certificate':cert,'burgers_coherence_max_error':err,'quantum_free_ring':quant,'constructive_repeated_transitions':targets,'phase_coefficients':{'nu':str(nu.subs(subs)),'lambda_tilt':str(lam.subs(subs))}}
(root/'results/v9_verification.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='low_mode_certificate'},indent=2))
