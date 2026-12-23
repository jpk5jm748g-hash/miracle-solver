"""Local Python checks: analytic results in the manuscript, not interval certificates."""
import json, math, sys
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.linalg import svdvals
from fractions import Fraction as F
# Exact gauge identity: matrices with rational real entries; omit common i.
import itertools
H=[F(0),F(2),F(5),F(9)]
# parity even 0,2; odd 1,3. W and D real symmetric in this toy example.
D=[[F(0) for j in H] for i in H]; W=[[F(0) for j in H] for i in H]
for i,j,d,w in [(0,1,3,1),(0,3,2,-2),(2,1,4,-2),(2,3,5,1)]:
    D[i][j]=D[j][i]=F(d); W[i][j]=W[j][i]=F(w)
a,b=0,2; ns=[1,3]
T=sum(D[b][n]*W[n][a]/(H[a]-H[n])+W[b][n]*D[n][a]/(H[b]-H[n]) for n in ns)
Tv=sum((H[b]-H[n])*D[b][n]*W[n][a]/(H[a]-H[n])+(H[n]-H[a])*W[b][n]*D[n][a]/(H[b]-H[n]) for n in ns)
comm=sum(D[b][n]*W[n][a]-W[b][n]*D[n][a] for n in ns)
assert Tv==(H[b]-H[a])*T+comm
# historical Eq. (5) coefficients at an explicitly illustrative input s^2
alpha=1/137.035999084; sw2=0.23857; rho=1.00063
p=rho*(-0.5+2*sw2-0.00261)-0.01014
n=rho*(0.5-0.00282)-0.00242
Q=-2*(1-alpha/(2*math.pi))*(55*p+78*n)
Qtree=55*(1-4*sw2)-78
slope=-4*55*rho*(1-alpha/(2*math.pi))
# finite horizon coherent pulse transfer derivative K_N. All phases removable by diagonal unitaries.
def K(N,a,r):
    i,j=np.indices((N,N)); m=i-j; x=np.zeros((N,N)); positive=m>=1; z=m[positive]
    x[positive]=(1-r*r)*a*z*(a*r)**(z-1)
    return x
rings=[]
for a in [0.9,0.99]:
    steady=4*a*a/(1-a*a)**2
    for N in [2,8,32,128]:
        def f(r): return 4*svdvals(K(N,a,r))[0]**2
        grid=np.linspace(0,1,101); vals=np.array([f(r) for r in grid]); j=np.argmax(vals)
        opt=minimize_scalar(lambda r:-f(r),bounds=(grid[max(0,j-1)],grid[min(100,j+1)]),method='bounded',options={'xatol':1e-12})
        choices=[(float(grid[j]),float(vals[j])),(float(opt.x),float(-opt.fun)),(0.,f(0.)),(1.,f(1.))]
        r,v=max(choices,key=lambda x:x[1]); assert v<=steady*(1+1e-10)
        if N==2: assert abs(v-4*a*a)<1e-10
        rings.append(dict(a=a,N=N,r_numeric=r,QFI_per_input_photon=v,steady_bound=steady,fraction_of_steady=v/steady))
# arithmetic in Table III, including worst rounding difference of printed values
vals=list(map(F,['-0.0018','0.8594','0.0391','-0.0055','-0.0028','0.0026','0.0003','-0.00377']))
final=F('0.8893'); gap=final-sum(vals); round_bound=7*F('0.00005')+F('0.000005')+F('0.00005')
assert gap>round_bound
# exact scalar Newton certificate (not an atomic RCC calculation)
x0=F(1,8); B=F(4,5); L=F(2); delta=F(1,64); rad=F(1,64)
assert B*delta+B*L*rad*rad/2<=rad and B*L*rad<1
# Gaussian potential and weak density uniform-norm bounds in atomic units.
R1,R2=4.8,5.0; a0fm=52917.7210903; s1=R1/(a0fm*math.sqrt(3));s2=R2/(a0fm*math.sqrt(3))
Vdiff=55*math.sqrt(2/math.pi)*abs(1/s1-1/s2)
rhodiff=(2*math.pi)**(-1.5)*abs(s1**-3-s2**-3)
# exact dimensionless Uehling mass integral: integral t>=1 f(t)/t^2 = 2/5.
# L1 kernel in Hartree*a0^3 = 4 Z alpha^3 / 15 (m^-2 converted via a0=1/(alpha*m)).
U_L1=4*55*alpha**3/15
out=dict(newton=dict(B=str(B),L=str(L),delta=str(delta),radius=str(rad),contraction=str(B*L*rad)),nuclear=dict(R1_fm=R1,R2_fm=R2,Coulomb_sup_Eh=Vdiff,density_sup_a0m3=rhodiff,Uehling_L1_Eh_a0cubed=U_L1),environment=dict(python=sys.version,numpy=np.__version__),gauge=dict(length=str(T),velocity_div_i=str(Tv),commutator=str(comm)),electroweak=dict(sin2_illustrative=sw2,gAVp=p,gAVn=n,Q_tree=Qtree,Q_published_effective_formula=Q,dQ_dsin2=slope),ring=rings,table=dict(all_sum=str(sum(vals)),difference=str(gap),rounding_bound=str(round_bound),min_difference_if_rounding_only=str(gap-round_bound)))
print(json.dumps(out,indent=2))
