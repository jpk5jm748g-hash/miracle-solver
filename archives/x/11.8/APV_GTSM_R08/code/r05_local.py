"""R05 elementary local regression; not an external solver or experimental result."""
import math, json, sys
from fractions import Fraction as F
import numpy as np
from scipy.stats import beta
# Non-normal inverse counterexample and defect bound (exact infinity norm).
A=[[F(1),F(100)],[F(0),F(1)]]
B=[[F(1),F(-99)],[F(0),F(1)]]
matmul=lambda A,B:[[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
inf_norm=lambda A:max(sum(map(abs,row)) for row in A)
# A slightly scaled approximate inverse, with exact verified contraction.
B=[[F(999,1000),F(-999,10)],[F(0),F(999,1000)]]
BA=matmul(B,A); defect=[[F(i==j)-BA[i][j] for j in range(2)] for i in range(2)]
q=inf_norm(defect); bound=inf_norm(B)/(1-q)
assert q==F(1,1000) and bound==101
# Identical odd spectra, fixed dipole and weak sources, different response.
# Hminus=diag(1,2) or diag(2,1), E_a=0, D_{b,1}=1, W_{1,a}=i.
responses=[-F(1),-F(1,2)];assert responses[0]!=responses[1]
# Form factor sharp bounds for prescribed mean squared radius and bounded support.
m=4.8**2;R=8.;qs=[.025,.05,.1,.2,.3,math.pi/R]
sinc=lambda x:1. if x==0 else math.sin(x)/x
bounds=[]
for qv in qs:
    lo=sinc(qv*math.sqrt(m));hi=1-m/R**2+(m/R**2)*sinc(qv*R)
    assert lo<=hi
    # An interior two-shell mixture with exactly the same mean squared radius.
    t0,t1=4.,36.;p=(m-t0)/(t1-t0);v=(1-p)*sinc(qv*math.sqrt(t0))+p*sinc(qv*math.sqrt(t1))
    assert lo-1e-15<=v<=hi+1e-15
    bounds.append(dict(q_fm_inv=qv,lower=lo,upper=hi,width=hi-lo,gaussian=math.exp(-qv*qv*m/6),two_shell=v))
# Readout interval exercise, using synthetic counts and simultaneous exact binomial marginal intervals.
# Signal mean m_s=b+g theta, calibrations m_+=b+g and m_-=b-g.
# Counts are illustrative, not apparatus data.
counts=[(5010,10000),(9000,10000),(1000,10000)];alpha=.05/3
intervals=[]
for k,n in counts:
    lo=0 if k==0 else beta.ppf(alpha/2,k,n-k+1)
    hi=1 if k==n else beta.ppf(1-alpha/2,k+1,n-k)
    intervals.append([2*lo-1,2*hi-1])
(s,p,t)=intervals
glo=(p[0]-t[1])/2;ghi=(p[1]-t[0])/2
assert glo>0
# theta = (2s-p-t)/(p-t). Its extrema on a box with p>t occur at corners.
import itertools
vals=[(2*a-b-c)/(b-c) for a,b,c in itertools.product(s,p,t)]
lo,hi=min(vals),max(vals)
assert lo<=.0025<=hi
out={'python':sys.version,'numpy':np.__version__,'nonnormal':{'eigenvalues':[1,1],'inverse_infinity_norm':101,'approx_inverse_defect':str(q),'inverse_bound':str(bound)},'isospectral_response_imag':[str(v) for v in responses],'nuclear_form_factor':{'assumed_rms_fm':4.8,'assumed_support_fm':R,'bounds':bounds},'readout':{'synthetic_counts':counts,'means_intervals':intervals,'gain_interval':[glo,ghi],'theta_interval':[lo,hi],'coverage_at_least':.95}}
# Mixed radiative derivative check in a finite parity-resolved model.
# Parameters arbitrary and dimensionless; use Hermitian even V, odd D,W.
Hp=np.diag([0.,3.]);Hm=np.array([[1.,.1],[.1,2.]])
Vp=np.array([[.3,.2],[.2,-.1]]);Vm=np.array([[.4,-.3],[-.3,.2]])
D=np.array([[.4,.9],[1.1,-.5]]) # odd-to-even map: rows odd, columns even
W=1j*np.array([[.6,-.7],[.2,.8]])
Dp=.03*D;Wp=-.02*W
I=np.eye(2); a=I[:,0]; b=I[:,1]
Ra=np.linalg.inv(-Hm);Rb=np.linalg.inv(3*I-Hm)
da=I[:,1]*Vp[1,0]/(-3);db=I[:,0]*Vp[0,1]/3
Ra1=Ra@(Vm-Vp[0,0]*I)@Ra;Rb1=Rb@(Vm-Vp[1,1]*I)@Rb
T=D.T.conj()@Ra@W+W.T.conj()@Rb@D
T1=Dp.T.conj()@Ra@W+D.T.conj()@Ra1@W+D.T.conj()@Ra@Wp+Wp.T.conj()@Rb@D+W.T.conj()@Rb1@D+W.T.conj()@Rb@Dp
exact=db.conj()@T@a+b.conj()@T@da+b.conj()@T1@a
def amp(h):
    ep,U=np.linalg.eigh(Hp+h*Vp);U*=np.sign(np.diag(U));aa,bb=U.T
    w=W+h*Wp;d=D+h*Dp;hm=Hm+h*Vm
    return bb.conj()@(d.T.conj()@np.linalg.solve(ep[0]*I-hm,w)+w.T.conj()@np.linalg.solve(ep[1]*I-hm,d))@aa
h=1e-5;fd=(amp(h)-amp(-h))/(2*h);assert abs(fd-exact)<1e-8
out['radiative_derivative']={'analytic_imag':float(exact.imag),'finite_difference_imag':float(fd.imag),'abs_difference':float(abs(fd-exact)),'model_only':True}
print(json.dumps(out,indent=2))
