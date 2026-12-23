#!/usr/bin/env python3
"""Exact local model certificate, no external FEM or microscopic bath fit."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, log10
import json, sys, sympy as s
from sympy.polys.matrices import DomainMatrix
P=Path(__file__).resolve().parent
R=s.Rational; I=s.I; x=s.symbols('x',real=True)
u=R('.640003');v=R('64.070732');O=R(5000);nb=R('.0000062'); warm="--warm" in sys.argv; nm=R('.1') if warm else nb
k=[R('.001'),R('.1'),R('.0001')];B=[10,100,1]; l2=[k[j]*B[j]/4 for j in range(3)]
K=s.diag(u,v,0,*B);L=s.diag(*l2)
G=s.Matrix([[0,0,R('.15')],[0,0,R('1.5')],[R('.15'),R('1.5'),0]])
C=G.row_join(s.eye(3)).col_join(L.row_join(s.zeros(3)));J=G.row_join(s.zeros(3)).col_join(s.zeros(3,6))
A=(-K/2).row_join(O*s.eye(6)+C-J).col_join((-(O*s.eye(6)+C+J)).row_join(-K/2))
# Auxiliary coordinates d'_j=lambda_j d_j; corresponding scaled diffusion.
D0=s.diag(u/2,v/2,0,B[0]*l2[0]*(R(1,2)+nb),B[1]*l2[1]/2,B[2]*l2[2]*(R(1,2)+nm));D=s.diag(D0,D0)
pairs=[(i,j) for i in range(12) for j in range(i,12)]; n=len(pairs);idx={ij:i for i,ij in enumerate(pairs)}
Q=s.zeros(n,n);rhs=s.zeros(n,1)
for rr,(i,j) in enumerate(pairs):
    rhs[rr]=-D[i,j]
    for a in range(12):
        Q[rr,idx[tuple(sorted((a,j)))]]+=A[i,a];Q[rr,idx[tuple(sorted((i,a)))]]+=A[j,a]
scale=s.ilcm(*[z.q for z in Q],*[z.q for z in rhs]);dm=DomainMatrix.from_Matrix(Q*scale).convert_to(s.ZZ);dr=DomainMatrix.from_Matrix(rhs*scale).convert_to(s.ZZ)
sol,sd=dm.solve_den(dr);sol=sol.to_Matrix()/sd
V=s.Matrix(12,12,lambda i,j:sol[idx[tuple(sorted((i,j)))]]);assert A*V+V*A.T+D==s.zeros(12)
ld,dd=V.LDLdecomposition(hermitian=False);assert all(dd[j,j]>0 for j in range(12))
na=(V[1,1]+V[7,7]-1)/2;vb=2*V[2,2];assert na>=0 and vb>0
print('exact Lyapunov PASS',float(na),float(vb),flush=True)
M0=(K/2+I*C).row_join(I*J).col_join((-I*J).row_join(K/2-I*C-2*I*O*s.eye(6)))
co=(-M0).charpoly().all_coeffs();z=-I*x;pol=lambda e:s.Poly(e,x,extension=I)
DP=pol(sum(co[j]*z**(12-j) for j in range(13)));BB=s.eye(12);adj=[BB]
for j in range(1,12):
    BB=(-M0*BB+co[j]*s.eye(12)).applyfunc(s.expand);adj.append(BB)
assert (-M0*BB+co[12]*s.eye(12)).applyfunc(s.expand)==s.zeros(12)
def cf(i,j):return pol(sum(adj[h][i,j]*z**(11-h) for h in range(12)))
def sq(p):return s.Poly(p.as_expr()*s.conjugate(p.as_expr()),x,domain=s.QQ)
def realp(p):return s.Poly(s.re(s.expand(p.as_expr())),x,domain=s.QQ)
def positive(p):
    p=s.Poly(p,x,domain=s.QQ);assert p.LC()>0 and p.eval(0)>0
    # Exact real-root isolation (continued-fraction method); no frequency sampling.
    assert p.intervals()==[]
DD=sq(DP);positive(DD);print('exact determinant positivity PASS',flush=True)
C01=cf(1,0);assert C01==cf(0,1)
Re=-realp(C01*pol(s.conjugate(DP.as_expr())));R0=Re.eval(0)/DD.eval(0);assert R0>0
DDm=s.Poly(DD.as_expr().subs(x,-x),x);Rem=s.Poly(Re.as_expr().subs(x,-x),x)
M=R(12);Hden=DD*DDm;hnum=s.Poly((Re*DDm+Rem*DD)/2-Hden*(R0-M*x*x),x,domain=s.QQ)
assert hnum.nth(0)==hnum.nth(1)==0;positive(hnum.exquo(s.Poly(x*x,x)));print('global even curvature PASS',flush=True)
def up(q,scale=10**16):
    q=F(q);a=isqrt(q.numerator*scale**2//q.denominator);return F(a+int(F(a,scale)**2<q),scale)
def down(q,scale=10**16):
    q=F(q);return F(isqrt(q.numerator*scale**2//q.denominator),scale)
def ceil(q,scale=10**12):return F((F(q)*scale).__ceil__(),scale)
def floor(q,scale=10**12):return F((F(q)*scale).__floor__(),scale)
atan=lambda q,N=24: (sum(((-1)**j*F(1,q)**(2*j+1)/(2*j+1) for j in range(N)),F(0)),sum(((-1)**j*F(1,q)**(2*j+1)/(2*j+1) for j in range(N+1)),F(0)))
a,b=atan(5);c,d=atan(239);pl=F('3.14159265358979');ph=F('3.14159265358980');assert pl<16*a-4*d<=16*b-4*c<ph
alpha0=down(u*v)*F(R0);curv=ceil(up(u*v)*F(M),10**6);N=ceil(na,10**12);VX=ceil(vb,10**9);T=F('.002');alpha=alpha0-curv/(3*10**12*T*T);assert alpha>F('.998')
wr=[u,v,R(0),l2[0]*B[0],l2[1]*B[1],l2[2]*B[2]];occ=[R(0),R(0),R(0),nb,R(0),nm];res={}
for name,j,row,ext,out,ucap,ncap in [('forward',0,1,u,v,R('.0165'),R('.00016') if warm else R('.000024')),('reverse',1,0,v,u,R('.065'),R('.00016') if warm else R('.000012'))]:
    num=out*sum((wr[h]*(occ[h]*sq(cf(row,h))+(1+occ[h])*sq(cf(row,h+6))) for h in range(6)),s.Poly(0,x));positive(ncap*DD-num)
    positive(ucap*DD-ext*sq(cf(1,j)));wcap=R(9);positive(wcap*DD-ext*sq(cf(2,j)+cf(8,j)));print('global noise and response PASS',name,flush=True)
    rate=2*pl*10**6;Mnorm=up(9*N*VX*T)+up(F(ucap)/rate*VX)+up(F(wcap)/rate*N)
    dT=(2*ph*10**10/F(64170732))*Mnorm*Mnorm;assert dT<1
    n=F(ncap);t=2*n;m=min(down(1-n),(alpha-up(t*(1+t-alpha**2)))/(1+t));assert m>0
    lin=m*m;pnl=2*up(dT)/(1+dT);final=1-(up(1-lin)+pnl)**2;assert final>F('.99')
    res[name]={'normal_amplitude_lower':float(floor(alpha)),'normal_amplitude_squared_lower':float(floor(alpha**2)),'global_noise_upper':float(ncap),'optical_response_squared_cap':float(ucap),'mechanical_displacement_response_squared_cap':float(wcap),'linear_fidelity_lower':float(floor(lin)),'D_upper':float(ceil(dT)),'nonlinear_model_fidelity_lower':float(floor(((1-dT)/(1+dT))**2)),'combined_target_fidelity_lower':float(floor(final)),'exact_final_lower':str(final)}
U=F('640.003');Vv=F('640.70732');Bb=F(900000);W=F(u);kl=F('.001');width=F('.01')
L0=1+1/Vv+(1+Vv)**2/(Bb*Vv);ec=U/(1+U)/L0;assert ec==F(json.loads((P/'results_r06.json').read_text())['joint_pointwise_resource']['eta_exact']);assert Vv*Vv<1+Bb
expo=2*ph*(W+2*kl)/width
z=F(9,11);ln10=sum((2*z**(2*j+1)/(2*j+1) for j in range(100)),F(0));assert ln10>F('2.3') and expo<F(176)*F('2.3') and ec>F('.99')
report={'python':sys.version.split()[0],'sympy':s.__version__,'colored_doubled_finite_gate':{'aux_width_MHz':[10,100,1],'mechanical_bath_n':float(nm), 'microwave_internal_bath_n':float(nb), 'mechanical_local_n':float((V[2,2]+V[8,8]-1)/2),'optical_n_upper':float(N),'mechanical_X_variance_upper':float(VX),'real_response_center_lower':float(floor(alpha0)),'curvature_cap':float(curv),'gate_seconds':float(T),'forward':res['forward'],'reverse':res['reverse']},'band_gap':{'pointwise_cap_exact':str(ec),'gap_formula':'eta_c exp(-2*pi*(W_i+2*k_L)/bandwidth)','exponent_upper':float(expo),'gap_strictly_greater_than':'9.9e-177','log10_gap_approx':log10(float(ec))-float(expo)/2.302585092994046},'scope':'Exact finite effective reservoir and local quantum pump model; not microscopic bath or finite chip.'}
(P/('results_r08_warm.json' if warm else 'results_r08.json')).write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
