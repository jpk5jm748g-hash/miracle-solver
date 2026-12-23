"""Integer fixed-point certificate for the SAVED finite-range angular model.
No physical Bessel coefficient or full-wave material uncertainty is certified.
NumPy/SciPy eigenpairs and mpmath quadrature nodes are proposals only.
All acceptance inequalities use exact integers/Fraction.
"""
import pathlib, json, math, sys, time
from fractions import Fraction as R
import numpy as np
from scipy.linalg import eigh
import mpmath as mp
P=pathlib.Path(__file__).resolve().parent
D=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else P.parent/'Reproducibility'
S=2**48; B=2**24; N=30; ns=list(range(-15,15)); dt=R(180,128); M=32; SUB=16

def read(name):return json.loads((D/name).read_text(),parse_float=R)
def q(x):return round(R(x)*S)
def z(a,b=None):return np.asarray(a,dtype=np.int64),np.zeros_like(a,dtype=np.int64) if b is None else np.asarray(b,dtype=np.int64)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def adj(a):return a[0].T,-a[1].T
def mag(a):return int(max(np.max(np.abs(a[0])),np.max(np.abs(a[1]))))
def rawmul(a,b,mat):
    ah,al=np.divmod(a,B);bh,bl=np.divmod(b,B)
    op=np.matmul if mat else np.multiply
    n=a.shape[-1] if mat else 1
    # Bound every intermediate dot product and cross sum before computing.
    ahm=int(np.max(np.abs(ah)));bhm=int(np.max(np.abs(bh)))
    assert n*max(ahm*bhm,(ahm+bhm)*(B-1),(B-1)**2)<2**61
    hh=op(ah,bh);cross=op(ah,bl)+op(al,bh);ll=op(al,bl)
    u,v=np.divmod(cross,B)
    assert n*(B-1)**2+(B-1)*B<2**62
    return hh+u+(v*B+ll)//S

def mul(a,b,mat=False):
    # Each real product rounded down; each complex entry error < 3/S.
    return rawmul(a[0],b[0],mat)-rawmul(a[1],b[1],mat),rawmul(a[0],b[1],mat)+rawmul(a[1],b[0],mat)
def mm(a,b):return mul(a,b,True)
def nsq(a):return sum(int(x)**2 for x in a[0].ravel())+sum(int(x)**2 for x in a[1].ravel())
def up(x,scale=10**30):
    x=R(x);return R((x.numerator*scale+x.denominator-1)//x.denominator,scale)
def sqrtup(x,scale=10**30):
    x=R(x); assert x>=0
    n=(x.numerator*scale*scale+x.denominator-1)//x.denominator
    return R(math.isqrt(n)+1,scale) if n else R(0)
def fn(a):return sqrtup(R(nsq(a),S*S))
def fp(a):return (a[0]+1j*a[1])/S
def fromfloat(a):return z(np.rint(a.real*S).astype(np.int64),np.rint(a.imag*S).astype(np.int64))
def identity(n):return z(np.eye(n,dtype=np.int64)*S)

# 32-point Gauss proposals, checked by exact moments (not assumed exact).
mp.mp.dps=85
X,W=mp.gauss_quadrature(M,'legendre')
xs=[R(mp.nstr(x,65)) for x in X];ws=[R(mp.nstr(w,65)) for w in W]
assert all(-1<x<1 for x in xs) and all(w>0 for w in ws)
mom=[abs(sum(w*x**k for x,w in zip(xs,ws))-(R(0) if k%2 else R(2,k+1))) for k in range(2*M)]
h=dt/(2*SUB)
times=[(2*j+1+x)*h for j in range(SUB) for x in xs]+[dt]
tq=np.array([q(t) for t in times],np.int64)[None,:]
weights=ws*SUB
Hmax=R(120); A=2*Hmax*h
quad_factor=SUB*h*(sum(mom[k]*A**k/math.factorial(k) for k in range(2*M))+(2+sum(ws))*A**(2*M)/math.factorial(2*M))
# Exact Machin formula with alternating-series remainder.
def arctan_bounds(n):
    x=R(1,n); a=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(45))
    b=a-x**91/91
    return b,a
lo5,hi5=arctan_bounds(5);lo239,hi239=arctan_bounds(239)
pilo=16*lo5-4*hi239;pihi=16*hi5-4*lo239
period=q(pilo+pihi)
assert max(abs(R(period,S)-2*pilo),abs(R(period,S)-2*pihi))<R(1,S)
# Range-reduced x = quantized (lambda*t - k*2*pi)/4, |x|<=1.
# 22 Taylor terms, error <150/S + 1e-20, then two squarings.
pe=R(150,S)+R(1,10**20)
for _ in range(2):pe=up(2*pe+pe*pe+R(3,S))
pe+=R(160,S) # time rounding, product floor, period error, division by four

def phases(l):
    angle=rawmul(l[:,None],tq,False)
    k=(angle+period//2)//period
    assert int(np.max(np.abs(k)))<=30
    x=(angle-k*period)//4
    assert int(np.max(np.abs(x)))<=S
    term=z(np.full(x.shape,S,np.int64));total=term
    for k in range(1,23):
        term=(rawmul(term[1],x,False)//k,rawmul(-term[0],x,False)//k)
        total=add(total,term)
    for _ in range(2):total=mul(total,total)
    return total

C=read('coulomb_common.json')['four_over_Z_angular_Fourier_coeff'];K=read('quantum_projected.json')['coulomb_harmonics_dimless'];J=read('jet_control.json')
ss={2:J['sine_2_fourier_coefficient'],4:J['sine_4_fourier_coefficient'],6:J['sine_6_fourier_coefficient']}
scale=R('7558904.5036261855') # freeze exact decimal of inherited floating-point coefficient
control=list(map(R,read('exact_ac_pulse.json')['amplitudes_decimal_exact']));assert len(control)==128 and sum(control)==0
outside=list(range(-26,-15))+list(range(15,26))
def matrices(v,rows,cols):
    ar=[];ai=[];maxrow=R(0)
    for m in rows:
        rr=[];ii=[];row=R(0)
        for n in cols:
            d=m-n
            r=R(n*(n+1),2) if not d else scale*(K.get(str(abs(d)),R(0)) if abs(d)%2 else -C.get(str(abs(d)),R(0)))/2
            im=v*(1 if d>0 else -1)*ss.get(abs(d),R(0))/ss[2] if d else R(0)
            rr.append(q(r));ii.append(q(im));row+=abs(r)+abs(im)
        ar.append(rr);ai.append(ii);maxrow=max(maxrow,row)
    return z(ar,ai),maxrow
Y=z(np.eye(N,dtype=np.int64)[:,[14,15,16]]*S);E=R(0);tail=R(0);records=[];start=time.monotonic()
# For an N by 3 slice of any fixed-point matrix product, 100/S is ample.
r=R(100,S)
for j,v in enumerate(control):
    H,hrow=matrices(v,ns,ns);O,_=matrices(v,outside,ns)
    assert hrow<=Hmax and np.array_equal(H[0],H[0].T) and np.array_equal(H[1],-H[1].T)
    ee,qq=eigh(fp(H)); Q=fromfloat(qq); l=np.rint(ee*S).astype(np.int64)
    assert int(np.max(np.abs(l)))<=120*S
    a=fn(sub(mm(Q,adj(Q)),identity(N)))+R(3*N,S)
    qn=1+a # ||Q|| <= sqrt(1+a) <= 1+a
    # residual for the exact rational H, not only quantized H.
    rr=fn(sub(mm(H,Q),mm(Q,z(np.diag(l)))))+R(6*N,S)+R(2*N,S)*qn
    # exact V(t)=Q exp(-i lambda t) Q^*, discrepancy from true U(t)
    ev=a+dt*rr*qn
    assert fn(Y)<=2
    co=mm(adj(Q),Y);p=phases(l)
    # stack independent 30x3 samples as columns of one matrix.
    a1=(co[0][:,None,:],co[1][:,None,:]);b1=(p[0][:,:,None],p[1][:,:,None]);tmp=mul(a1,b1)
    Kt=mm(Q,(tmp[0].reshape(N,-1),tmp[1].reshape(N,-1)))
    loc=qn*((1+pe)*r+pe*qn*2+r)+r
    # Uniform Frobenius error of each approximate propagated code isometry.
    E=up(E+2*ev+loc)
    F=mm(O,Kt)
    On=fn(O)+R(2*N,S) # actual rectangular O coefficient rounding bound
    ferr=On*E+R(2*N,S)*3+r # all approximate code states have Frobenius norm <3
    assert E<R(1,1000) and On<=10
    # Integral of squared residual: positive quadrature and exact Taylor remainder.
    fr=F[0].reshape(len(outside),-1,3);fi=F[1].reshape(len(outside),-1,3)
    qsum=R(0)
    for k,w in enumerate(weights):
        qsum+=w*R(nsq((fr[:,k,:],fi[:,k,:])),S*S)
    qsum*=h
    qe=3*On*On*quad_factor
    seg=sqrtup(dt)*(sqrtup(qsum)+sqrtup(dt)*ferr+sqrtup(qe))
    tail=up(tail+seg)
    Y=(Kt[0][:,-3:].copy(),Kt[1][:,-3:].copy())
    records.append(dict(segment=j,orthogonality_upper=float(a),eigen_residual_upper=float(rr),propagation_F_upper=float(E),O_norm_upper=float(On),residual_L1_upper=float(seg),quadrature_error_upper=float(qe)))
    if j%16==0: print(j,float(E),float(tail),flush=True)
# Compare to exact target, up to rational unit global phase.
T=np.eye(3,dtype=complex);T[1:,1:]=np.array([[1,-1j],[-1j,1]])/math.sqrt(2)
phase=np.angle(np.trace(T.conj().T@fp(Y)[[14,15,16],:]));t=R(str(math.tan(phase/2)))
phaseR=(1-t*t)/(1+t*t);phaseI=2*t/(1+t*t)
# exact target phase; 1/sqrt(2) rounded to fixed point by integer arithmetic
v2=math.isqrt(S*S//2);Tq=z(np.zeros((N,3),dtype=np.int64));Tq[0][14,0]=S;Tq[0][15,1]=v2;Tq[0][16,2]=v2;Tq[1][15,2]=-v2;Tq[1][16,1]=-v2
TT=mul(Tq,z(q(phaseR),q(phaseI)));diff=sub(Y,TT)
# Exact integer Gram (no floating-point eigensolver in the acceptance test).
Re=[[sum(int(diff[0][k,i])*int(diff[0][k,j])+int(diff[1][k,i])*int(diff[1][k,j]) for k in range(N)) for j in range(3)] for i in range(3)]
Im=[[sum(int(diff[0][k,i])*int(diff[1][k,j])-int(diff[1][k,i])*int(diff[0][k,j]) for k in range(N)) for j in range(3)] for i in range(3)]
# Positive definiteness of z^2 I-Gram by exact principal minors.
def pd(z0):
    ds=[z0*z0*S*S-Re[i][i] for i in range(3)]
    a,b,c=ds
    xy=Re[0][1]**2+Im[0][1]**2;yz=Re[1][2]**2+Im[1][2]**2;xz=Re[0][2]**2+Im[0][2]**2
    triple=(Re[0][1]*Re[1][2]-Im[0][1]*Im[1][2])*Re[0][2]+(Re[0][1]*Im[1][2]+Im[0][1]*Re[1][2])*Im[0][2]
    return a>0 and a*b-xy>0 and a*b*c-a*yz-b*xz-c*xy-2*triple>0
low=0;hi=10**12
assert pd(R(hi,10**12))
while hi-low>1:
    mid=(low+hi)//2
    if pd(R(mid,10**12)):hi=mid
    else:low=mid
endpoint=R(hi,10**12)+E+R(100,S)

out={'model':'frozen decimal coefficients of 30-mode finite-range angular Hamiltonian, exact rational 128-segment zero-area pulse','phase_error_upper':float(pe),'max_exact_moment_error':float(max(mom)),'quadrature_remainder_factor':float(quad_factor),'endpoint_propagation_F_upper':float(E),'endpoint_code_op_upper':float(endpoint),'infinite_finite_range_angular_tail_L1_upper':float(tail),'angular_combined_upper_without_physical_coefficient_tail':float(endpoint+tail),'combined_exact_rational':str(endpoint+tail),'all_coefficients_physical_error_certified':False,'original_high_Fourier_tail_not_recertified':True,'seconds':time.monotonic()-start,'segments':records}
(P/'angular_integer_certificate.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='segments'},indent=2))
