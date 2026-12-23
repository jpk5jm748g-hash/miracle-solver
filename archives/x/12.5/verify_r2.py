"""R2 reproducibility. Analytic bounds are distinct from floating-point tests."""
import json, math, pathlib, platform
from fractions import Fraction as F
import numpy as np
from scipy.linalg import eigh
import mpmath as mp
ROOT=pathlib.Path(__file__).resolve().parent
mp.mp.dps=70
# Parity identity exact mod 4, and nuisance annihilation exact integer.
assert all(n*n%4==n%2 for n in range(1000))
w=np.array([-5,8,-3],dtype=int); i=np.array([1,2,3]); assert int(w.sum())==int(w@(i*i))==0
contrast=5*mp.exp(-1)-8*mp.exp(-4)+3*mp.exp(-9)
assert contrast>0
# Exact symbolic-in-rational arithmetic signs and certified path bracket.
T=v=F(1); dmax=F(2,5); xi=F(10); Qmax=F(3,50)
A=lambda c:c*T-c*c/v
Q=lambda c:c*c*T-4*c**3/(3*v)
f=lambda c:2*xi*c*A(c)-1
c0=min(dmax,v*T/2)
# Root lies strictly below exposure and geometric caps.
lo,hi=F(0),c0
assert f(lo)<0<f(hi)
for _ in range(160):
    mid=(lo+hi)/2
    if f(mid)<0:lo=mid
    else:hi=mid
assert f(lo)<=0<=f(hi) and Q(hi)<Qmax
c=float((lo+hi)/2); q=float(Q((lo+hi)/2)); area=float(A((lo+hi)/2))
qfi=area**2*math.exp(-2*float(xi)*q)
# Numerical independent grid of feasible plateau paths plus trapezoidal integration.
cs=np.linspace(0,float(c0),10001); As=cs-cs**2; Qs=cs**2-4*cs**3/3
assert qfi>=np.max((As**2*np.exp(-20*Qs))[Qs<=float(Qmax)])-1e-12
s=np.linspace(0,1,20001); path=np.minimum(np.minimum(c,s),1-s)
assert abs(np.trapezoid(path,s)-area)<1e-8 and abs(np.trapezoid(path**2,s)-q)<1e-8
# Random Lipschitz paths, endpoint constraints, and global theorem numerical challenge.
rng=np.random.default_rng(20261128)
for k in range(300):
    x=np.linspace(0,1,101); y=np.zeros_like(x)
    for l in range(1,len(x)-1):
        lower=max(0,y[l-1]-.01); upper=min(.4,1-x[l],y[l-1]+.01)
        y[l]=rng.uniform(lower, max(lower,upper))
    assert np.max(np.abs(np.diff(y)))<=.01000000001
    aa=np.trapezoid(y,x); qq=np.trapezoid(y*y,x)
    if qq<=float(Qmax):assert aa*aa*np.exp(-20*qq)<=qfi+1e-10
# Coherent Fock tail bounded by positive series ratio; no cancellation in 1-CDF.
a=mp.mpf(2); mu=a*a; j=25; beta=mp.mpf('1e-9')
first=mp.exp(-mu)*mu**(j+1)/mp.factorial(j+1)
tail_upper=first/(1-mu/(j+2)); tail=mp.fsum(mp.exp(-mu)*mu**n/mp.factorial(n) for n in range(j+1,150))
assert tail<=tail_upper
M=lambda j:16*(j+4)**2
C=mp.mpf(3)/2*M(j)
err=beta*C*(2+mp.pi/12*(M(j+4)+M(j)))+2*mp.sqrt(tail_upper)
assert err<1
# Rigorous rational enclosure: exp(4)>54 from a positive Taylor sum,
# pi<22/7, tail geometric ratio, and an exact rational upper square-root bound.
assert sum((F(4)**k/F(math.factorial(k)) for k in range(17)), F(0))>54
p_upper=F(4)**26/F(math.factorial(26))/54/(1-F(4,27))
sqrt_upper=F(1,2000000)  # 5e-7
assert p_upper<sqrt_upper**2
err_rational=F(1,10**9)*F(3,2)*M(j)*(2+F(22,84)*(M(j+4)+M(j)))+2*sqrt_upper
assert err_rational<F(164,1000)
assert 1-err_rational**2>F(973,1000)
# Higher ratio for floating-point comparison only, with two cutoffs.
def cat_sim(dim, ratio=1e-4):
    b=np.diag(np.sqrt(np.arange(1,dim)),1); n=np.arange(dim,dtype=float)
    X=b+b.T; V=np.linalg.matrix_power(X,4)
    H=np.diag(n)+ratio*V
    t=math.pi/(12*ratio)
    initial=np.array([math.exp(-2)*2**int(k)/math.sqrt(math.factorial(int(k))) for k in n]); initial/=np.linalg.norm(initial)
    e,U=eigh(H); out=U@(np.exp(-1j*t*e)*(U.T@initial))
    out*=np.exp(1j*t*(n+ratio*(6*n+3)))
    target=np.exp(-.5j*np.pi*n*n)*initial
    fid=abs(np.vdot(target,out))**2
    return fid,out
fid1,out1=cat_sim(48); fid2,out2=cat_sim(64)
assert abs(fid1-fid2)<1e-7
assert abs(np.vdot(out1,out2[:48]))**2>1-1e-7
# Exact rational memory margin; compare scalar exponential memory to finite embedding.
eta=(F(1,10)+F(3,10)/(3-1))/(2-1); assert eta==F(1,4)
# dot z=(-2+.1)z+.3u, dot u=z-3u. Both eigenvalues < -1.
mat=np.array([[-1.9,.3],[1.,-3.]])
evals,evecs=np.linalg.eig(mat); assert max(evals)<-1
for t in np.linspace(0,10,101):
    z=(evecs@(np.exp(evals*t)*np.linalg.solve(evecs,[1.,0.])))[0]
    assert abs(z)<=math.exp(-t)/(1-float(eta))+1e-12
# Exact transfer optimum against grid, with gamma=1, G=10.
G=10.; gamma=1.; ts=math.atan(2*G/gamma)/G
transfer=math.exp(-gamma*ts)*4*G*G/(gamma*gamma+4*G*G)
times=np.linspace(0,math.pi/(2*G),10001)
assert transfer>=np.max(np.exp(-gamma*times)*np.sin(G*times)**2)-1e-12
# Algebraic detector square identity with exact rational complex components.
# hbar=1, chi=2+3i, B=4, C=1-2i, X=(|C|^2+.25)/B.
B=F(4); X=(F(5)+F(1,4))/B
lhs=B+X/13+2*F(1*2+(-2)*3,13)
rhs=(F((1+2*4)**2+(-2+3*4)**2)/B+F(1,4)/B)/13
assert lhs==rhs
# Simulated data-free contrast coefficient and an illustrative statistical resolution.
# No observed data are generated or claimed. Binary error radius for n shots only.
nshot=100000; delta=.05; eps=math.sqrt(2*math.log(6/delta)/nshot)
# R1 physical scale (explicitly not a device).
hbar=1.054571817e-34; m=4*math.pi/3*(50e-9)**3*2200; Om=2*math.pi*100e3
xz=math.sqrt(hbar/(2*m*Om)); alpha10=10e-9/(4*xz)
# High precision bracket reporting using exact rational endpoints.
mpf=lambda r:mp.mpf(r.numerator)/r.denominator
res={"method":"analytical and exact rational path/sign certificates; mpmath tail estimate; finite-matrix floating-point benchmark, not experiment", "path":{"c_lower":str(lo),"c_upper":str(hi),"c_star":c,"Q":q,"A":area,"scaled_QFI":qfi,"exposure_cap":float(Qmax)},"cat":{"alpha":2,"cutoff":j,"beta_over_Omega_bound":str(beta),"poisson_tail_upper":str(tail_upper),"analytic_vector_error_upper_approx":str(err),"squared_fidelity_lower_approx":str(1-err**2),"analytic_vector_error_rational_upper":str(err_rational),"certified_squared_fidelity_lower":0.973,"matrix_beta_over_Omega":1e-4,"fidelity_dim48":fid1,"fidelity_dim64":fid2,"R1_alpha_for_10nm":alpha10,"R1_separation_for_alpha2_m":8*xz},"contrast_shape":str(contrast),"hoeffding_radius_n100000_delta05":eps,"memory":{"eta":str(eta),"embedding_eigenvalues":evals.tolist()},"swap":{"G_over_gamma":10,"gamma_T_star":ts,"eta_star":transfer},"environment":{"python":platform.python_version(),"numpy":np.__version__}}
(ROOT/'r2_results.json').write_text(json.dumps(res,indent=2)+'\n')
# Table values are labelled numerical, including the conservative analytic formula evaluation.
lines=[r'\begin{center}\small',r'\begin{tabular}{@{}p{.64\linewidth}r@{}}\toprule',r'Quantity & Result\\\midrule',f'Finite-speed optimum $c_*$ & {c:.10f}'+r'\\',f'Exposure $Q(c_*)$ & {q:.10f}'+r'\\',f'Area $A(c_*)$ & {area:.10f}'+r'\\',f'Scaled QFI $F_a\\hbar^2/m^2$ & {qfi:.10f}'+r'\\',f'Cat Poisson tail upper bound (approx.) & ${float(tail_upper):.3g}$'+r'\\',f'Duffing vector error bound (approx.) & {float(err):.8f}'+r'\\',f'Ideal target fidelity lower bound (approx.) & {float(1-err**2):.8f}'+r'\\',f'Finite-matrix fidelity ($48$ states) & {fid1:.8f}'+r'\\',f'Finite-matrix fidelity ($64$ states) & {fid2:.8f}'+r'\\',f'Point-mass collapse shape contrast & {float(contrast):.10f}'+r'\\',f'Weighted memory gain $\\eta$ (exact) & {eta}'+r'\\',f'Equal-loss transfer optimum & {transfer:.8f}'+r'\\\bottomrule',r'\end{tabular}',r'\end{center}',r'\noindent Exact rational checks also give vector error $<0.164$ and squared fidelity $>0.973$: use $\pi<22/7$, $\e^4>54$ from a finite positive Taylor sum, and the geometric Poisson-tail bound. The rational bisection encloses the dimensionless optimal plateau with width less than $10^{-47}$; the rational endpoints are in \texttt{r2\_results.json}. The Poisson and exponential values use 70-digit arithmetic, not interval arithmetic. All finite-matrix and grid assertions passed.']
(ROOT/'r2_results.tex').write_text('\n'.join(lines)+'\n')
print(json.dumps(res,indent=2))
