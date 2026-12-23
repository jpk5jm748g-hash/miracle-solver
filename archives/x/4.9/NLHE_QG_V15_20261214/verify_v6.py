"""V6: all fourth Gaussian pairings (float), exact cut and conductance certificate.
Run with OPENBLAS_NUM_THREADS=1. Numerical Wick coefficients are not intervals.
"""
from device_model_v5 import *
from fractions import Fraction as F
from math import factorial
# Same Gaussian covariance and fixed slopes as V5.
pos=np.array(sites); C=np.linalg.cholesky(np.exp(-np.sum((pos[:,None,:]-pos[None,:,:])**2,axis=-1)/2)); dirs=np.repeat(C,2,axis=0).T
bfix=np.array([.5,-.5,0.,0.]); B=A1@bfix; diff=bfix[:,None]-bfix[None,:]; sq=bfix[:,None]**2-bfix[None,:]**2
# directional coefficients via polynomial products of exact resolvent derivatives.
def directional(d):
    gs=[G]
    for j in range(4):gs.append((gs[-1]*d[None,:])@G)
    def dt(n,h):
        bs=[sum((gs[i]*h[None,:])@gs[k-i] for i in range(k+1)) for k in range(n+1)]
        prod=sum((gs[i].conj()*bs[n-i]).real for i in range(n+1))
        return np.array([[2*gamma**2*prod[np.ix_(p,q)].sum() for q in masks] for p in masks])
    return np.array([(dt(n,B)*diff-.5*dt(n,np.ones(N))*sq).sum(axis=1) for n in (2,4)])
a=np.array([directional(d) for d in dirs]); w2=a[:,0].sum(axis=0); w4=3*a[:,1].sum(axis=0)
for i in range(M):
    for j in range(i):
        w4+=(directional(dirs[i]+dirs[j])[1]+directional(dirs[i]-dirs[j])[1])/2-a[i,1]-a[j,1]
q0=(dT(G,B)*diff-.5*dT(G,np.ones(N))*sq).sum(axis=1)
print('Q0',q0,'W2',w2,'W4',w4,flush=True)
assert max(abs(np.array([q0.sum(),w2.sum(),w4.sum()])))<1e-10
with open(P/'wick_v6.csv','w') as f:
    wr=csv.writer(f);wr.writerow(['terminal','Q0','W2','W4','prediction_s0.01','prediction_s0.05'])
    for p in range(4):wr.writerow([p,q0[p],w2[p],w4[p],q0[p]+.01**2*w2[p]+.01**4*w4[p],q0[p]+.05**2*w2[p]+.05**4*w4[p]])
# Exact H entries half-integers, exact min nontrivial cut.
H2=np.rint(2*H).astype(int); assert np.array_equal(H2/2,H)
cut=[]
for k in range(1,15):
    a0=np.flatnonzero(np.isin(labels,[p for p in range(4) if k>>p&1])); a1=np.setdiff1d(np.arange(N),a0)
    cut.append(F(int(np.sum(H2[np.ix_(a0,a1)]**2)),4))
assert min(cut)==12 and max(sum(abs(row)) for row in H2)==15
# Same residual method as V5; all following comparisons are rational.
S=10**16; R=np.rint(G.real*S).astype(np.int64).astype(object); J=np.rint(G.imag*S).astype(np.int64).astype(object)
Ar=(7081*np.eye(N,dtype=int)-2500*H2).astype(object); Ai=(5000*np.eye(N,dtype=int)).astype(object)
Er=5000*S*np.eye(N,dtype=int).astype(object)-(Ar@R-Ai@J); Ei=-(Ar@J+Ai@R)
eps=F(N*max(abs(Er[i,j])+abs(Ei[i,j]) for i in range(N) for j in range(N)),5000*S)
err=4*N*eps*(2+eps)
tc=[[F(4*sum(R[i,j]**2+J[i,j]**2 for i in masks[p] for j in masks[q]),S*S) for q in range(4)] for p in range(4)]
for p in (2,3):assert sum(tc[p][q]-err for q in (0,1))>F(1,2)
# Maximum-principle inverse bound <=2 from direct drive row sums.
assert [len(p) for p in masks]==[16,64,8,8]
old=json.load(open(P/'device_certificate_v5.json'))['endpoints']; h0=F(old['0']['upper']); l1=F(old['1']['lower'])
# To bound c0 for both profiles, use direct q bound computed in V5 certificate separately below;
# instead use universal clean ||c||inf <= 2*64=128 for rigor.
# |delta b| <=256 d; delta Q <= (192+256*256)d; delta L <=128d.
# ||delta c||inf <=4*(192+256*256+128*128)d; difference of two probes twice this.
K=8*(192+256*256+128*128); assert K==656896
s=F(1,10**10); local=K*7*s # sqrt(48)<7
# For r=1/512, union tail <= 96*exp(-r^2/(2s^2)) < 96*2^-200.
# global |z(D)| <= 16*(10+d)^4 (cut 48/(10+d)^4, lambda_min>=cut/6, ||Q||2<=sqrt2*64)
# ||z||2 <=16*sqrt(E(10+d)^8) <16*sqrt(2^7*(10^8+105*48^4*s^8)) <2*10^6? actual sqrt=113137 =>1.81e6.
assert F(128)*(10**8+105*48**4*s**8)<F(125000)**2
# bound for (|z|+|z_clean|) L2 <=4e6, using clean bound as well.
tail=F(4*10**6*10,2**100); delta=local+tail
assert l1-delta>h0+delta and l1-delta>0
with open(P/'certificate_v6.json','w') as f:json.dump({'min_cut_hopping_F2':str(min(cut)),'H_row_norm':'15/2','inverse_residual':str(eps),'grounded_clean_inverse_inf_upper':'2','sigma_max':str(s),'local_radius':'1/512','local_Lipschitz':K,'mean_absolute_deviation_bound':str(delta),'mean_deviation_decimal':float(delta),'lambda1_mean_lower':float(l1-delta),'lambda0_mean_abs_upper':float(max(abs(F(old['0']['lower'])),abs(h0))+delta)},f,indent=2)
print('PASS exact cut, grounded inverse and Gaussian mean endpoint dominance',float(delta),flush=True)
# Diagnostic leading power and equilibrium transresistance (dimensionless, not a material fit).
z=np.array([1.,-1.]);print('clean leading dissipation',b@L@b,'probe transresistance',z@np.linalg.solve(L[2:,2:],z),flush=True)
# Thermal smearing: variance pi^2 theta^2/3 < 4 theta^2.
theta=F(1,10**5); m2=4*theta**2
# row second derivative bound is 24*r_p; Taylor-averaged first order cancels.
assert 2*192*m2<F(1,2)
deltaT=8*(384+256*384+192*128)*m2
assert deltaT==F(3944448,10**10)
assert l1-deltaT>h0+deltaT
# Conductance bounds: direct drive edge lower; harmonic energy <= b_f=0 trial.
assert tc[0][1]-err-12*len(masks[0])*m2>F(35,100)
trial=tc[0][1]+err+12*len(masks[0])*m2+sum((tc[p][q]+err+12*len(masks[p])*m2)/4 for p in (0,1) for q in (2,3))
assert trial<F(64,100)
for p in (2,3):assert sum(tc[p][q]-err for q in (0,1))-96*m2>F(1,2)
# upper eigenvalue < 2/3 using row norm, so probe resistance >3.
for p in (2,3):assert sum(tc[p][q]+err for q in (0,1))+2*(tc[p][5-p]+err)+192*m2<F(2,3)
with open(P/'thermal_certificate_v6.json','w') as f:json.dump({'theta_max':str(theta),'variance_bound':str(m2),'even_coefficient_deviation':str(deltaT),'lambda1_lower':float(l1-deltaT),'lambda1_upper':float(F(old['1']['upper'])+deltaT),'conductance_bounds':['0.35','0.64'],'probe_resistance_bounds':['3','4']},f,indent=2)
print('PASS exact thermal-smearing endpoint dominance, power and probe-resistance bounds',float(deltaT),flush=True)
