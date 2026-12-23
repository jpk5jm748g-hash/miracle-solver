"""V10: exact algebra checks and floating finite-mode diffusive benchmark.
No external solver or measurements. Full continuum/Markov proofs are in the text.
"""
from pathlib import Path
import json, math
import numpy as np
import sympy as s
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
R=s.Rational
# Radius: exact improved nonlinear remainder from field/reservoir splitting.
r=R(1,1000); beta=(1+r)/(1-5*r)
Kbound=(1+R(41,10)*beta)*(R(49,10)+R(7,5)*r)+(1+beta)*(R(21,5)+R(7,5)*r)
assert Kbound<34 and R(39,10)**2+1<R(41,10)**2
C=14; alpha=R(17,100); K=34
radius=alpha/(C*C*K)
assert radius==R(17,666400) and alpha/(C*K)<r
# Exact radial bracket determinant and reservoir rank.
a,b,c,d,rj,rk,rr,nj=s.symbols('a b c d rj rk R nj',real=True)
B=s.Matrix([[a*rk,-b*rk],[c*rj,d*rj]])
assert s.expand(B.det()-(a*d+b*c)*rj*rk)==0
assert s.im((a+s.I*b)*(c+s.I*d))==a*d+b*c
assert s.diff(-rr*rj*rj*nj,rj)==-2*rr*nj*rj
# V9 finite ring h=1, q=15pi/16: cos is strictly negative (q in (pi/2,pi)).
assert R(1,2)<R(15,16)<1
# Full-reservoir linear diffusive mode: exact Taylor coefficients.
k,v=s.symbols('k v',real=True)
M=s.Matrix([[-k*k/10-s.I*v*k,k*k/2,R(1,2)],[-k*k/2-R(14,5),-k*k/10-s.I*v*k,-R(9,20)],[-R(14,5),0,-R(12,5)]])
A0=M.subs(k,0); A1=M.diff(k).subs(k,0); A2=M.diff(k,2).subs(k,0)/2
e=s.Matrix([0,1,0]); ell=s.Matrix([[-R(39,10),1,-1]])
assert A0*e==s.zeros(3,1) and ell*A0==s.zeros(1,3) and (ell*e)[0]==1
assert A1*e==-s.I*v*e and (ell*A2*e)[0]==-R(41,20)
assert A0.charpoly().all_coeffs()==[1,R(12,5),R(7,5),0]
# Fixed-density contact Hamiltonian + gain/loss bookkeeping: three modes, finite N cap.
modes=(-1,0,1); cap=3
basis=[(a,b,c) for a in range(cap+1) for b in range(cap+1-a) for c in range(cap+1-a-b)]
index={v:i for i,v in enumerate(basis)}; dim=len(basis)
ann=[]
for j in range(3):
    mat=s.zeros(dim)
    for col,x in enumerate(basis):
        if x[j]:
            y=list(x);y[j]-=1; mat[index[tuple(y)],col]=s.sqrt(x[j])
    ann.append(mat)
cre=[a.T for a in ann]; num=s.diag(*[sum(x) for x in basis]); eye=s.eye(dim)
kin=sum((k*k*cre[i]*ann[i] for i,k in enumerate(modes)),s.zeros(dim))
H=R(1,2)*kin
for i,p in enumerate(modes):
 for j,q in enumerate(modes):
  for l,r0 in enumerate(modes):
   for m,t in enumerate(modes):
    if p+q==r0+t: H+=R(1,32)*cre[i]*cre[j]*ann[l]*ann[m]
H=s.simplify(H)
assert H==H.T and s.simplify(H*num-num*H)==s.zeros(dim)
p=[R(1,10),R(1,5),R(1,10)]; loss=[1+R(1,5)*k*k for k in modes]
LdN=s.zeros(dim); sumJJ=s.zeros(dim)
for i in range(3):
 for op,rate in [(ann[i],loss[i]),(cre[i],p[i])]:
    JJ=rate*op.T*op; sumJJ+=JJ
    LdN+=rate*op.T*num*op-(JJ*num+num*JJ)/2
expected=sum(p)*eye+sum(((p[i]-loss[i])*cre[i]*ann[i] for i in range(3)),s.zeros(dim))
for j,x in enumerate(basis):
 if sum(x)<cap: assert s.simplify(LdN[j,j]-expected[j,j])==0
 assert LdN[j,j]<=expected[j,j] # hard cap blocks the upward flux only
assert LdN==s.diag(*list(LdN.diagonal()))
G=-s.I*H-sumJJ/2
assert s.simplify(G+G.conjugate().T+sumJJ)==s.zeros(dim)
# Exact four-mode (three field + one reservoir) counter balance, total cap 3.
basis4=[(a,b,c,d) for a in range(cap+1) for b in range(cap+1-a) for c in range(cap+1-a-b) for d in range(cap+1-a-b-c)]
ix4={x:i for i,x in enumerate(basis4)}; d4=len(basis4); A4=[]
for j in range(4):
 mat=s.zeros(d4)
 for col,x in enumerate(basis4):
  if x[j]:
   y=list(x);y[j]-=1;mat[ix4[tuple(y)],col]=s.sqrt(x[j])
 A4.append(mat)
N4=s.diag(*[sum(x[:3]) for x in basis4]); V4=s.diag(*[x[3] for x in basis4]); K4=s.diag(*[x[0]+x[2] for x in basis4]); T4=N4+V4
raise4=s.zeros(d4)
for col,x in enumerate(basis4):
 if sum(x)<cap:
  y=list(x);y[3]+=1;raise4[ix4[tuple(y)],col]=1
P0=R(12,5); gr=R(7,6); scat=[R(1,10),R(1,5),R(3,10)]
conv=[A4[j].T*A4[3] for j in range(3)]
convop=sum((scat[j]*conv[j].T*conv[j] for j in range(3)),s.zeros(d4))
conv_expected=V4*(sum(scat)*s.eye(d4)+sum((scat[j]*A4[j].T*A4[j] for j in range(3)),s.zeros(d4)))
assert s.simplify(convop-conv_expected)==s.zeros(d4)
channels=[(raise4,P0),(A4[3],gr)]+[(A4[j],loss[j]) for j in range(3)]+[(conv[j],scat[j]) for j in range(3)]
def dissipator_adjoint(obs):
 result=s.zeros(d4)
 for op,rate in channels:
  jj=op.T*op;result+=rate*(op.T*obs*op-(jj*obs+obs*jj)/2)
 return s.simplify(result)
pumpdiag=s.diag(*[P0 if sum(x)<cap else 0 for x in basis4])
assert dissipator_adjoint(T4)==pumpdiag-N4-gr*V4-R(1,5)*K4
assert dissipator_adjoint(N4)==convop-N4-R(1,5)*K4
assert dissipator_adjoint(V4)==pumpdiag-gr*V4-convop
# Numerical small-wave-number check in carrier frame, using odd enlargement
# factors to maintain the antiperiodic holonomy. No stochastic simulation claim.
vs=15*np.pi/16; nu=2.05; K0=np.pi/8
Afun=s.lambdify((k,v),M,'numpy'); es=np.array([0.,1.,0.]); times=np.linspace(0,8,161)
errs={}; ds={}
for m in (5,9,17,33,65):
 ep=1/m; kk=ep*K0; A=Afun(kk,vs); ev=np.linalg.eigvals(A); lam=ev[np.argmin(abs(ev+1j*vs*kk))]
 target=-nu*K0*K0; scaled=(lam+1j*vs*kk)/ep**2
 err=[]
 for T in times:
    z=expm((A+1j*vs*kk*np.eye(3))*T/ep**2)@es
    err.append(np.linalg.norm(z-es*np.exp(target*T)))
 errs[str(m)]=float(max(err)); ds[str(m)]={'scaled_lambda_real':float(scaled.real),'scaled_lambda_imag':float(scaled.imag),'absolute_dispersion_error':float(abs(scaled-target))}
assert errs['65']<errs['5']/5
fig,ax=plt.subplots(figsize=(6.2,3.6)); xx=np.array([1/int(m) for m in errs]); yy=np.array(list(errs.values())); ax.loglog(xx,yy,'o-',label='Full 3-component propagator');ax.loglog(xx,yy[-1]*xx/xx[-1],':',label='First-order reference');ax.set_xlabel('Inverse ring enlargement');ax.set_ylabel('Max sampled propagator error');ax.legend(fontsize=8);ax.grid(alpha=.18);fig.tight_layout();fig.savefig(root/'figures/v10_diffusive_limit.pdf');plt.close(fig)
out={'scope':'Exact rational/symbolic local checks; finite-dimensional propagator benchmark is floating point; no measurement or external solver.', 'K_bound_exact':str(Kbound),'K_bound_float':float(Kbound),'new_radius':str(radius),'new_radius_float':float(radius),'improvement_over_V9':str(R(56,34)),'bracket_edge_determinant':'r_j r_k Im(c_jk c_kj)','reservoir_bracket':'-2 R n_j r_j','quantum_basis_dimension':dim,'quantum_cap':cap,'quantum_number_and_no_jump_identities':'PASS','reservoir_counter_basis_dimension':d4,'counter_number_balance':'PASS','nu':str(-(ell*A2*e)[0]),'diffusive_propagator_error':errs,'dispersion':ds}
(root/'results/v10_verification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
