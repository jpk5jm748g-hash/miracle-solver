"""Local analytic regression tests (not a physical Cs solver or interval eigenanalysis)."""
from fractions import Fraction as F
from pathlib import Path
import json, math, itertools
import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_sylvester
ROOT=Path(__file__).resolve().parents[1]
# Exact 2x2 block inertia identity: det(H-tI)=(C-t)S(t).
a,b,c=F(1),F(1,2),F(4)
checks=[]
for t in [F(-1),F(0),F(9,10),F(1),F(2),F(3)]:
    s=a-t-b*b/(c-t); assert (c-t)*s==(a-t)*(c-t)-b*b
    lo=a-t-b*b/(c-t); hi=a-t
    assert lo<=s<=hi
    checks.append([str(t),str(s),int(s<0)])
# Joint eigenblock and response residual test with known finite target subspaces.
rng=np.random.default_rng(1206)
Q,_=np.linalg.qr(rng.normal(size=(8,8))); H=Q@np.diag([0.,.02,2.,2.03,5.,6.,7.,8.])@Q.T
R,_=np.linalg.qr(rng.normal(size=(5,5))); Ho=R@np.diag([-2.,1.,3.,4.,9.])@R.T
W=rng.normal(size=(5,8)); D=rng.normal(size=(8,5))
records=[]; blocks=[]
for ids in [[0,1],[2,3]]:
    V,_=np.linalg.qr(Q[:,ids]+.0001*rng.normal(size=(8,2)))
    B=V.T@H@V; P=Q[:,ids]@Q[:,ids].T; Fm=H@V-V@B
    other=np.setdiff1d(np.arange(8),ids)
    vals=np.linalg.eigvalsh(H); delta=min(abs(vals[other,None]-np.linalg.eigvalsh(B)).ravel())
    eta=np.linalg.norm(Fm,'fro')/delta; assert eta<1
    eig,G0=np.linalg.eigh(V.T@P@V); G=G0@np.diag(np.sqrt(eig))@G0.T
    U=P@V@np.linalg.inv(G); A=U.T@H@U
    e=np.sqrt(2)*eta; gamma=np.sqrt(1-eta**2); center=np.trace(B)/len(ids)
    d=(np.linalg.norm(Fm,2)+2*(1-gamma)*np.linalg.norm(B-center*np.eye(len(ids)),2))/gamma
    gap=min(abs(np.linalg.eigvalsh(Ho)[:,None]-np.linalg.eigvalsh(B)).ravel())-d
    assert gap>0
    X=solve_sylvester(-Ho,A,W@U)
    Y=solve_sylvester(-Ho,B,W@V)+1e-5*rng.normal(size=(5,2))
    rr=W@V-(Y@B-Ho@Y)
    z=(np.linalg.norm(rr,'fro')+np.linalg.norm(W,2)*e+np.linalg.norm(Y,'fro')*d)/gap
    errs=[np.linalg.norm(U-V,'fro'),np.linalg.norm(A-B,2),np.linalg.norm(X-Y,'fro')]
    assert all(x<=y+1e-12 for x,y in zip(errs,[e,d,z]))
    records.append(dict(eta=float(eta),gap_lower=float(gap),errors=list(map(float,errs)),bounds=list(map(float,[e,d,z]))))
    blocks.append((U,V,X,Y,e,z))
Ua,Va,Xa,Ya,ea,za=blocks[0];Ub,Vb,Xb,Yb,eb,zb=blocks[1]
M=Ub.T@D@Xa+Xb.T@D.T@Ua; M0=Vb.T@D@Ya+Yb.T@D.T@Va
err=np.linalg.norm(M-M0,'fro'); bound=np.linalg.norm(D,2)*(za+zb+eb*np.linalg.norm(Ya,'fro')+ea*np.linalg.norm(Yb,'fro'))
assert err<=bound
# Nuclear moment tail inequality: exact point mass mixture, global fixed-RMS nonidentifiability.
mu=F(486,100)**2; A=F(100); m2=F(0); excess=F(0)
for t,w in [(F(0),F(1,2)),(2*mu,F(1,2))]:
    m2+=w*t*t; excess+=w*max(F(0),t-A)
assert excess<=m2/(4*A)
# Sharpness of t^2/(4A) at t=2A.
assert (2*A-A)==(2*A)**2/(4*A)
nucleon=F(84,100)
rad=[math.sqrt(float(F(x)**2+nucleon**2)) for x in ['4.65','4.86','5.07']]
# Numerical verification of schematic massless r^-5 Fourier-tail error, not a loop calculation.
# Substitute x=q*r; integrate x>=qR and compare analytic logarithmic term.
def sinc(x):return np.sinc(x/np.pi)
disp=[]
for qR in [.01,.1,.5,1.]:
    val,qe=quad(lambda x:(sinc(x)-1)/x**3,qR,np.inf,epsabs=1e-9,limit=500)
    rem=abs(val+math.log(1/qR)/6)
    assert rem<=1+1/240
    disp.append(dict(qR=qR,scaled_integral=val,scaled_remainder=rem,quadrature_error_estimate=qe))
# Exact nonnegative componentwise inverse certificate, illustrative calibration.
G=[[F('0.02'),F('0.035')],[F('0.01'),F('0.025')]]
qhat=[F('0.002'),F('0.05')]; eps=[F('0.0001'),F('0.0002')]
h=[eps[i]+sum(G[i][j]*abs(qhat[j]) for j in range(2)) for i in range(2)]
A0=[[1-G[0][0],-G[0][1]],[-G[1][0],1-G[1][1]]]
det=A0[0][0]*A0[1][1]-A0[0][1]*A0[1][0]
bounds=[(A0[1][1]*h[0]-A0[0][1]*h[1])/det,(-A0[1][0]*h[0]+A0[0][0]*h[1])/det]
assert max(map(sum,G))<1 and all(x>0 for x in bounds)
assert all(sum(A0[i][j]*bounds[j] for j in range(2))==h[i] for i in range(2))
# Exact exhaustive endpoint check of all uncertain 2x2 transfer matrices and error signs.
# L=[[1,-1/2],[0,1/2]], |Delta|=[[.01,.01],[.02,.05]].
count=0; worst=[F(0),F(0)]
for signs in itertools.product([-1,1],repeat=6):
    d00,d01,d10,d11=[F(s)*F(v) for s,v in zip(signs,['.01','.01','.02','.05'])]
    A=[[1+d00-d10/2,d01-d11/2],[d10/2,1+d11/2]]
    # L y = L M theta + L e; the synthetic epsilon is on L e.
    rhs=[qhat[i]-signs[4+i]*eps[i] for i in range(2)]
    dt=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    th=[(rhs[0]*A[1][1]-A[0][1]*rhs[1])/dt,(A[0][0]*rhs[1]-rhs[0]*A[1][0])/dt]
    for i in range(2):
        x=abs(th[i]-qhat[i]);assert x<=bounds[i];worst[i]=max(worst[i],x)
    count+=1
out=dict(block_inertia_exact=checks,block_response_float=records,amplitude_float=dict(error=float(err),bound=float(bound)),nuclear=dict(point_neutron_reported_fm=[4.86,.21],nucleon_smearing_model_rms_fm=.84,physical_neutron_fm_at_minus1sd_central_plus1sd=rad),dispersion_float=disp,calibration_exact=dict(bounds=list(map(str,bounds)),bounds_decimal=list(map(float,bounds)),corner_cases=count,max_corner_errors=list(map(float,worst))))
(ROOT/'data/r06_local.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
