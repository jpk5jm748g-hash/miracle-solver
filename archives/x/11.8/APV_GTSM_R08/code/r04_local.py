"""R04 exact rational regression + numerical illustrative checks. No external solver."""
from fractions import Fraction as F
import json, math, sys
import numpy as np
from scipy.integrate import quad
# Goal-oriented corrected resolvent, exact fractions for a 3-dimensional indefinite diagonal block.
a=list(map(F,['-2','3','7'])); d=list(map(F,['3','-1','2'])); w=list(map(F,['1','4','-3']))
x=[w[i]/a[i]+F(i+1,100) for i in range(3)]
y=[d[i]/a[i]-F(3-i,200) for i in range(3)]
dot=lambda x,y:sum(u*v for u,v in zip(x,y))
r=[w[i]-a[i]*x[i] for i in range(3)]; z=[d[i]-a[i]*y[i] for i in range(3)]
exact=sum(d[i]*w[i]/a[i] for i in range(3)); naive=dot(d,x); corrected=naive+dot(y,r)
err=exact-corrected; assert err==sum(z[i]*r[i]/a[i] for i in range(3)); gap=min(abs(t) for t in a)
assert err**2<=dot(r,r)*dot(z,z)/gap**2
# Rounding and spectroscopy anchors. NIST neutral Cs handbook; energies relative to ionization limit.
cm_per_Eh=219474.6313632; ion=31406.46766
levels={'6s':0.,'6p1/2':11178.2686,'7s':18535.529,'7p1/2':21765.35}
E={k:(v-ion)/cm_per_Eh for k,v in levels.items()}
# These are spectroscopic pair separations, not certified many-body spectral gaps.
seps={k:min(abs(E[k]-E[j]) for j in ['6p1/2','7p1/2']) for k in ['6s','7s']}
# Gaussian vs uniform sphere fourth and sixth moments, exact coefficients.
gauss4=F(5,3); ball4=F(25,21); gauss6=F(35,9); ball6=F(125,81)
assert gauss4-ball4==F(10,21)
# Subtracted r^-5 distribution in radial test f=exp(-r^2); analytically scale-change check.
f=lambda r:math.exp(-r*r)
# integrate small-r stable expm1 series
rem=lambda r: (r**4/2-r**6/6+r**8/24-r**10/120) if r<1e-3 else math.expm1(-r*r)+r*r
# finite functional 4pi (0,R) subtraction f0 + f2*r^2, plus (R,infty) f.
def I(R):return 4*math.pi*(quad(lambda r:rem(r)/r**3,0,R,epsabs=1e-10)[0]+quad(lambda r:f(r)/r**3,R,np.inf,epsabs=1e-10)[0])
R1,R2=.5,1.3
# f0=1, f2=-1; I(R2)-I(R1)=-4pi*int_{R1}^{R2}(f0+f2 r^2)/r^3 dr
pred=-4*math.pi*(.5*(R1**-2-R2**-2)-math.log(R2/R1)); obs=I(R2)-I(R1);assert abs(pred-obs)<1e-8
# deterministic ellipsoid robust estimation benchmark: linear nuisance offset and bounded drift signature
s=np.array([1.,-1.,-1.,1.]); X=np.ones((4,1)); B=np.array([1.,0.,0.,0.])[:,None]; Sigma=np.diag([1.,2.,3.,4.]); rho=3.
A=np.column_stack([s,X]); target=np.array([1.,0.]); C=Sigma+rho*rho*B@B.T
def est(M):
    Y=np.linalg.solve(M,A);return Y@np.linalg.solve(A.T@Y,target)
b0,b1=est(Sigma),est(C);loss=lambda b:float(b@C@b)
assert np.max(abs(A.T@b1-target))<1e-12 and loss(b1)<loss(b0)
out={'environment':{'python':sys.version,'numpy':np.__version__},'dual_residual':{'exact':str(exact),'naive':str(naive),'corrected':str(corrected),'naive_error':float(abs(exact-naive)),'corrected_error':float(abs(err)),'certificate':math.sqrt(float(dot(r,r)*dot(z,z)))/float(gap)},'NIST':{'binding_Eh':E,'pair_separation_Eh':seps,'delta_7s6s_Eh':E['7s']-E['6s']},'nuclear_moments':{'gaussian_m4_R4':str(gauss4),'uniform_m4_R4':str(ball4),'difference_m4_R4':str(gauss4-ball4),'gaussian_m6_R6':str(gauss6),'uniform_m6_R6':str(ball6)},'dispersion_scale':{'R1':R1,'R2':R2,'numerical':obs,'analytic':pred,'abs_difference':abs(pred-obs)},'robust_estimator':{'ordinary_weights':b0.tolist(),'minimax_weights':b1.tolist(),'ordinary_worst_MSE':loss(b0),'minimax_worst_MSE':loss(b1),'ratio':loss(b1)/loss(b0)}}
print(json.dumps(out,indent=2))
