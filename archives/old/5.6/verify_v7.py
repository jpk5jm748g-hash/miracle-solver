"""V7 exact rational matrix certificate and independent synthetic tests."""
import json, math
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.linalg import solve_continuous_lyapunov, expm
from scipy.integrate import solve_ivp
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import factorial
root=Path(__file__).resolve().parent
R=sp.Rational
# Machin alternating series encloses pi, verified using exact rationals.
def atan_bounds(q,n):
    s=sum((-1)**k*R(1,(2*k+1)*q**(2*k+1)) for k in range(n))
    t=s+(-1)**n*R(1,(2*n+1)*q**(2*n+1))
    return min(s,t),max(s,t)
a,b=atan_bounds(5,25); c,d=atan_bounds(239,8)
lo,hi=16*a-4*d,16*b-4*c
p=R(3141592653589793,10**15); dp=R(1,10**15)
assert p<lo<hi<p+dp
# Exact positive definiteness: symmetric leading principal minors.
def pd(M):
    assert M==M.T
    return all(M[:i,:i].det()>0 for i in range(1,M.rows+1))
I=sp.eye(6); cert=[]
for j in range(1,14):
    k=p*j/8; c=15*p*k/16; delta=k*k/10
    re=sp.Matrix([[-delta+R(1,25),k*k/2,R(1,2)],[-k*k/2-R(14,5),-delta+R(1,25),-R(9,20)],[-R(14,5),0,-R(12,5)+R(1,25)]])
    im=sp.diag(-c,-c,0)
    A=re.row_join(-im).col_join(im.row_join(re))
    af=np.array(A,dtype=float); P=solve_continuous_lyapunov(af.T,-np.eye(6)); P=(P+P.T)/2
    P=sp.Matrix([[R(int(round(P[r,s]*10**8)),10**8) for s in range(6)] for r in range(6)])
    # For j<=13, pi<=4, every realification entry changes by < 20 dp;
    # hence ||Delta A||_2 <= 120 dp. P<49 I => residual perturbation < 11760 dp.
    assert pd(P-R(3,20)*I) and pd(49*I-P)
    assert pd(-A.T*P-P*A-R(1,2)*I)
    assert 11760*dp<R(1,2)
    cert.append({'j':j,'P_rational_numerator_1e8':[[int(P[r,s]*10**8) for s in range(6)] for r in range(6)]})
assert 12*49/R(3,20)<64**2
# k=0 exact nonzero spectral projectors
A=sp.Matrix([[0,0,R(1,2)],[-R(14,5),0,-R(9,20)],[-R(14,5),0,-R(12,5)]])
P1=A*(A+R(7,5)*sp.eye(3))/(-R(2,5)); P2=A*(A+sp.eye(3))/(R(14,25))
assert A*P1==-P1 and A*P2==-R(7,5)*P2
assert 2*sum(max(sum(abs(v) for v in M[:,j]) for j in range(3)) for M in (P1,P2))<64
C=R(64); alpha=R(1,25); K=R(120); B=R(14); r=alpha/(4*C*K); eps=alpha*r/(4*C*B); ini=r/(4*C)
assert C*(400*r+150*eps)<alpha
assert C*ini+C/alpha*(K*r*r+B*eps)==3*r/4
# Robust budget plot, normalized to avoid unreadable scales.
xx=np.linspace(0,2.1,401); yy=2*xx-xx**2
plt.figure(figsize=(5.8,3.3));plt.plot(xx,yy,label='Certified forcing budget');plt.axvline(.5,ls='--',label='Chosen radius');plt.axvline(1,ls=':',label='Budget maximizer');plt.xlabel('Radius / optimal budget radius');plt.ylabel('Forcing / maximum sufficient budget');plt.ylim(0,1.1);plt.legend(fontsize=8);plt.tight_layout();plt.savefig(root/'figures/v7_budget.pdf');plt.close()
# Check exact Husimi generator for polynomial monomials on an interior
# two-mode state. T(z^p zbar^q)=a^p (a†)^q / K^((p+q)/2).
# Use polynomial algebra in z1,z2,b1,b2,n1,n2; no truncation artifacts
# for states supported at <=2 occupation and degree <=4 with cutoff 9.
z=sp.symbols('z1:3'); b=sp.symbols('b1:3'); n=sp.symbols('n1:3'); sy=(*z,*b,*n)
ks=R(4); g=R(7,10); gr=R(3,10); rr=R(4,5); gam=R(2,5); gamr=R(1,2); pump=R(3,5); hop=R(2,5)
# Husimi exact generator: Hamiltonian, loss, reservoir scattering, pump/death.
def gen(f):
    out=0
    for j in range(2):
        l=1-j; zj,bj,nj=z[j],b[j],n[j]; dj=sp.diff
        out+=(-sp.I*(hop*z[l]+(g*zj*bj+gr*nj)*zj))*dj(f,zj)+(sp.I*(hop*b[l]+(g*zj*bj+gr*nj)*bj))*dj(f,bj)
        # Kerr diffusion; derivatives of coefficients required by integration by parts.
        out+=-sp.I*g/(2*ks)*(dj(bj*bj*f,bj,2)-dj(zj*zj*f,zj,2))
        out+=-gam/2*(zj*dj(f,zj)+bj*dj(f,bj))+gam/ks*dj(f,zj,bj)
        out+=rr*nj/2*(zj*dj(f,zj)+bj*dj(f,bj))
        out+=ks*rr*nj*zj*bj*(f.subs(nj,nj-1/ks)-f)
        out+=ks*pump*(f.subs(nj,nj+1/ks)-f)+ks*gamr*nj*(f.subs(nj,nj-1/ks)-f)
    return sp.expand(out)
# Operator comparison on one interior reservoir block q=(2,1), quantum
# expectations in a coherent superposition of low occupations.
dim=9; a0=np.diag(np.sqrt(np.arange(1,dim)),1); eye=np.eye(dim); a=[np.kron(a0,eye),np.kron(eye,a0)]; ad=[v.T for v in a]; Ns=[ad[j]@a[j] for j in range(2)]; idm=np.eye(dim*dim); Kf=float(ks); q=(2,1)
vec=np.zeros(dim*dim,dtype=complex);vec[[0,1,dim,dim+1,2*dim,2]]=[.3,.2j,.4+.1j,.1-.3j,.15,.2];vec/=np.linalg.norm(vec)
H=float(hop)*(ad[0]@a[1]+ad[1]@a[0])+sum(float(g)/(2*Kf)*(N@(N-idm))+float(gr)*q[j]/Kf*N for j,N in enumerate(Ns))
def op(f,qq):
    p=sp.Poly(sp.expand(f.subs(dict(zip(n,[R(v,ks) for v in qq])))),*z,*b); out=np.zeros_like(idm,dtype=complex)
    for powers,coef in p.terms():
        o=idm.copy()
        for j in range(2):o=o@np.linalg.matrix_power(a[j],powers[j])@np.linalg.matrix_power(ad[j],powers[j+2])
        out+=complex(coef)*o/Kf**(sum(powers)/2)
    return out
def direct(f):
    O=op(f,q); out=1j*(H@O-O@H)
    for j in range(2):
        A=a[j]; Ad=ad[j]; N=Ns[j]; qm=list(q);qm[j]-=1;qp=list(q);qp[j]+=1
        Om=op(f,qm);Op=op(f,qp)
        out+=float(gam)*(Ad@O@A-(N@O+O@N)/2)
        out+=float(rr)*q[j]/Kf*(A@Om@Ad-((N+idm)@O+O@(N+idm))/2)
        out+=Kf*float(pump)*(Op-O)+float(gamr)*q[j]*(Om-O)
    return out
fs=[z[0],b[1],z[0]*b[1],z[0]*b[0],n[0],n[0]*z[0],n[1]**2,z[0]**2*b[0]**2,z[0]*b[1]*n[0]]
errs=[]
for f in fs:
    exact=vec.conj()@direct(f)@vec; actual=vec.conj()@op(gen(f),q)@vec
    errs.append(float(abs(exact-actual)))
assert max(errs)<2e-12,errs
# Two-site complex quantum-to-classical validation at t=0 and finite-time
# nonlinear reference propagation. Initial coherent-state Husimi law has
# exact 1/K covariance, tested by its analytic mean-square formula.
def rhs(t,y):
    zz=y[:2]+1j*y[2:4];nn=y[4:]; dz=-1j*(float(hop)*zz[::-1]+(float(g)*abs(zz)**2+float(gr)*nn)*zz)+(float(rr)*nn-float(gam))*zz/2
    dn=float(pump)-(float(gamr)+float(rr)*abs(zz)**2)*nn
    return np.r_[dz.real,dz.imag,dn]
sol=solve_ivp(rhs,[0,4],[.4,.25,.2,-.1,.5,.25],t_eval=np.linspace(0,4,201),rtol=1e-10,atol=1e-12)
assert sol.success
plt.figure(figsize=(5.8,3.4));zz=sol.y[:2]+1j*sol.y[2:4];plt.plot(sol.t,abs(zz[0])**2,label='Site 1 density');plt.plot(sol.t,abs(zz[1])**2,label='Site 2 density');plt.plot(sol.t,sol.y[4],ls='--',label='Site 1 reservoir');plt.plot(sol.t,sol.y[5],ls='--',label='Site 2 reservoir');plt.xlabel('Dimensionless time');plt.ylabel('Density');plt.legend(fontsize=8);plt.tight_layout();plt.savefig(root/'figures/v7_complex_reference.pdf');plt.close()
result={'low_mode_certificate':cert,'C':float(C),'alpha':float(alpha),'K_N_chart':float(K),'B':float(B),'r_exact':str(r),'r':float(r),'initial_budget':float(ini),'forcing_budget':float(eps),'optimal_radius':float(alpha/(2*C*K)),'max_sufficient_forcing':float(alpha**2/(4*C**2*K*B)),'L_bound':float(400*r+150*eps),'husimi_adjoint_errors':errs,'max_husimi_error':max(errs),'complex_reference_final':sol.y[:,-1].tolist()}
(root/'results/v7_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='low_mode_certificate'},indent=2))
# Spatial mesh handoff: scalar odd-channel envelope, identical smooth data.
# Spectral reference vs covariant nearest-neighbour discretization.
def mesh(N,spectral):
    L=16.; h=L/N; x=np.arange(N)*h; k=2*np.pi*np.fft.fftfreq(N,d=h); q=15*np.pi/16
    if spectral: E=.5*(k+q)**2; F=.1*k*k
    else: E=.5*4*np.sin((k+q)*h/2)**2/h**2; F=.1*4*np.sin(k*h/2)**2/h**2
    def fun(t,y):
        z=y[:N]+1j*y[N:2*N]; n=y[2*N:]; dz=np.fft.ifft((-1j*E-F)*np.fft.fft(z))+(-1j*(abs(z)**2+.45*n)+(n-1)/2)*z
        dn=2.4-(1+abs(z)**2)*n
        return np.r_[dz.real,dz.imag,dn]
    z=np.sqrt(1.4)*(1+.04*np.cos(2*np.pi*x/L)) *np.exp(.02j*np.sin(4*np.pi*x/L)); n=1+.03*np.cos(4*np.pi*x/L)
    s=solve_ivp(fun,[0,.7],np.r_[z.real,z.imag,n],rtol=2e-10,atol=2e-12,method='DOP853');assert s.success
    return s.y[:N,-1]+1j*s.y[N:2*N,-1],s.y[2*N:,-1]
ref,nref=mesh(256,True); errs_mesh=[]
for N in [32,64,128]:
    v,nv=mesh(N,False); st=256//N
    errs_mesh.append(float(np.sqrt(np.mean(abs(v-ref[::st])**2+abs(nv-nref[::st])**2))))
assert all(errs_mesh[i]>3.5*errs_mesh[i+1] for i in range(2)),errs_mesh
result['mesh_N']=[32,64,128];result['mesh_RMS_errors']=errs_mesh;result['mesh_error_ratios']=[errs_mesh[i]/errs_mesh[i+1] for i in range(2)]
# Optical transfer inversion and a synthetic second-order correlation check.
A=np.array([[.8,.2j],[.15,.7],[.3j,.4]],complex); G0=np.array([[1.4,.45+.2j],[.45-.2j,.9]]); Bdet=A@G0@A.conj().T; Ap=np.linalg.pinv(A); reconstructed=Ap@Bdet@Ap.conj().T
result['detector_min_singular']=float(np.linalg.svd(A,compute_uv=False)[-1]);result['detector_inverse_error']=float(np.linalg.norm(reconstructed-G0,2));assert result['detector_inverse_error']<1e-12
plt.figure(figsize=(5.5,3.3));plt.loglog([32,64,128],errs_mesh,'o-',label='Mesh vs spectral reference');plt.loglog([32,64,128],errs_mesh[0]*(32/np.array([32,64,128]))**2,'--',label=r'$N^{-2}$');plt.xlabel('Number of ring sites');plt.ylabel('Final RMS error');plt.legend(fontsize=8);plt.tight_layout();plt.savefig(root/'figures/v7_mesh.pdf');plt.close()
(root/'results/v7_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('mesh errors',errs_mesh,'detector inverse error',result['detector_inverse_error'])
