"""Independent finite-bias tests and rational residual certificate."""
from device_model_v5 import *
rows=[]
for lam in [0.,.25,.5,.75,1.]:
    A=(1-lam)*A0+lam*A1; Q,c=coefficients(A);rows.append([lam,*b[2:],*c,c[0]-c[1],*Q])
    print('lambda',lam,'b',b[2:],'c',c,'even transverse',c[0]-c[1], 'Qsum',sum(Q),flush=True)
with open(P/'device_v5.csv','w') as f:
    w=csv.writer(f);w.writerow(['lambda','b2','b3','c2','c3','c2_minus_c3','Q0','Q1','Q2','Q3']);w.writerows(rows)
for t in [.02,.01,.005]:
    vs=[]
    for s in [t,-t]:
        r=root(lambda v:currents(np.r_[s*vdrive,v],A1)[2:],s*b[2:],tol=1e-10)
        assert np.linalg.norm(r.fun)<1e-10
        vs.append(r.x)
    even=(vs[0]+vs[1])/(2*t*t)
    print('finite bias',t,'even',even,'err',np.max(abs(even-coefficients(A1)[1])),flush=True)
# Gauge and power checks for arbitrary voltage; reciprocity of all transmissions.
v=np.array([.01,-.009,.003,-.001]); j=currents(v,A1)
assert np.max(abs(T-T.T))<1e-12 and abs(sum(j))<1e-12 and v@j>=0
assert np.max(abs(j-currents(v+.07,A1)))<1e-12
print('PASS current conservation, gauge, passivity and reciprocity',flush=True)
# Exact certificate: rational complex approximate inverse, residual enclosed in Frobenius or row norm.
# All products below are Gaussian integer products using Python arbitrary-size integers.
S=10**16
R=np.rint(G.real*S).astype(np.int64).astype(object); J=np.rint(G.imag*S).astype(np.int64).astype(object)
# M0 = (mu+i) I-H = (7081 I-5000 H +5000 i I)/5000.
Ar=(7081*np.eye(N,dtype=int)-np.rint(5000*H).astype(int)).astype(object); Ai=(5000*np.eye(N,dtype=int)).astype(object)
Er=5000*S*np.eye(N,dtype=int).astype(object)-(Ar@R-Ai@J); Ei=-(Ar@J+Ai@R)
# ||G-Ghat||_2 <= ||G||_2 ||res||_2 <= N max-entry l1 error, gamma=2.
eps=F(N*max(abs(Er[i,j])+abs(Ei[i,j]) for i in range(N) for j in range(N)),5000*S)
assert eps<F(1,10**9)
# Exact rational intervals, standard arithmetic (not float intervals).
class B:
    def __init__(self,l,h=None):self.l=F(l);self.h=F(l if h is None else h)
    def __add__(self,o):
        o=cast(o);return B(self.l+o.l,self.h+o.h)
    __radd__=__add__
    def __neg__(self):return B(-self.h,-self.l)
    def __sub__(self,o):return self+-cast(o)
    def __rsub__(self,o):return cast(o)+-self
    def __mul__(self,o):
        o=cast(o);z=[a*b for a in [self.l,self.h] for b in [o.l,o.h]];return B(min(z),max(z))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=cast(o);assert o.l*o.h>0;return self*B(1/o.h,1/o.l)
    def fmt(self):return [float(self.l),float(self.h)]
def cast(o):return o if isinstance(o,B) else B(o)
# ||Ghat|| <= 1+eps, hence block Frobenius products error <= N times operator error.
Tb=np.empty((4,4),object)
for p in range(4):
    for q in range(4):
        num=sum(R[i,j]**2+J[i,j]**2 for i in masks[p] for j in masks[q]); x=F(4*num,S*S); err=4*N*eps*(2+eps);Tb[p,q]=B(x-err,x+err)
Lb=np.array([[-Tb[p,q] if p!=q else sum(Tb[p,r] for r in range(4) if r!=p) for q in range(4)] for p in range(4)],object)
def solve2(M,z):
    a,b,c,d=M[0,0],M[0,1],M[1,0],M[1,1];det=a*d-b*c;assert det.l>0;return [(d*z[0]-b*z[1])/det,(a*z[1]-c*z[0])/det]
bb=[B(F(1,2)),B(F(-1,2))]+solve2(Lb[2:,2:],[-sum(Lb[p,q]*F(1-2*q,2) for q in [0,1]) for p in [2,3]])
# dT with rational center Bdiag and operator error for Bdiag.
def derivative_intervals(Bdiag):
    center=[(x.l+x.h)/2 for x in Bdiag]; r=max((x.h-x.l)/2 for x in Bdiag); norm=max(abs(x) for x in center)
    # round center to rational fixed grid; account for rounding in r.
    z=np.array([int(x*S) for x in center],object); r+=F(1,S); norm+=F(1,S)
    Gr=(R*z)@R-(J*z)@J; Gi=(R*z)@J+(J*z)@R
    # dGhat=Ghat Bhat Ghat, error <= eps*(2+eps)*norm + r (||G||<=1).
    de=eps*(2+eps)*norm+r
    err=8*N*(de+eps*(1+eps)**2*norm)
    D=np.empty((4,4),object)
    for p in range(4):
        for q in range(4):
            val=F(8*sum(R[i,j]*Gr[i,j]+J[i,j]*Gi[i,j] for i in masks[p] for j in masks[q]),S**4)
            D[p,q]=B(val-err,val+err)
    return D
Eder=derivative_intervals([B(1)]*N)
cert={}
for lam in [0,1]:
    D=derivative_intervals([sum(bb)*F(1,4)]*N if lam==0 else [bb[p] for p in labels]);
    Q=[sum((bb[p]-bb[q])*D[p,q]-F(1,2)*(bb[p]*bb[p]-bb[q]*bb[q])*Eder[p,q] for q in range(4)) for p in range(4)]
    c=solve2(Lb[2:,2:],[-Q[2],-Q[3]]); z=c[0]-c[1]
    print('EXACT interval lambda',lam,z.fmt(),flush=True)
    cert[lam]={'lower':str(z.l),'upper':str(z.h),'display':z.fmt()}
# exact comparisons, including endpoint optimum and finite probe matrix invertibility
l0,h0=F(cert[0]['lower']),F(cert[0]['upper']);l1,h1=F(cert[1]['lower']),F(cert[1]['upper'])
assert max(abs(l0),abs(h0))<min(abs(l1),abs(h1)) or max(abs(l1),abs(h1))<min(abs(l0),abs(h0))
with open(P/'device_certificate_v5.json','w') as f:json.dump({'inverse_error':str(eps),'endpoints':cert},f,indent=2)
print('PASS exact rational endpoint optimization',flush=True)
