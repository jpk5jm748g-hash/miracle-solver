"""Exact rational certificates: all site-wise stochastic gate profiles, and finite-bias clean probe signal. NumPy/SciPy only propose centers."""
from device_model_v5 import *
from math import lcm
from scipy.optimize import root
S=10**16
H2=np.rint(2*H).astype(int); assert np.array_equal(H2,2*H)
muq=F(7081,5000); Sq=10**14
class B:
    def __init__(self,l,h=None):self.l=F(l);self.h=F(l if h is None else h);assert self.l<=self.h
    def __add__(self,o):o=cast(o);return B(self.l+o.l,self.h+o.h)
    __radd__=__add__
    def __neg__(self):return B(-self.h,-self.l)
    def __sub__(self,o):return self+-cast(o)
    def __rsub__(self,o):return cast(o)+-self
    def __mul__(self,o):
        o=cast(o);z=[a*b for a in [self.l,self.h] for b in [o.l,o.h]];return B(min(z),max(z))
    __rmul__=__mul__
    def __truediv__(self,o):o=cast(o);assert o.l*o.h>0;return self*B(1/o.h,1/o.l)
    def absmax(self):return max(abs(self.l),abs(self.h))
    def out(self):return {'lower':str(self.l),'upper':str(self.h),'decimal':[float(self.l),float(self.h)]}
def cast(o):return o if isinstance(o,B) else B(o)
def green_cert(E,U):
    Gc=green(float(E),np.array([float(u) for u in U])); R=np.rint(Gc.real*S).astype(np.int64).astype(object);J=np.rint(Gc.imag*S).astype(np.int64).astype(object)
    d=[E-u for u in U]; den=lcm(2,*(x.denominator for x in d)); a=np.array([int(x*den) for x in d],object); half=den//2
    # Exact M=(diag(E-U)-H+iI). Sparse real hopping product.
    HR=np.zeros((N,N),object);HJ=HR.copy()
    for i in range(N):
        for j in np.flatnonzero(H2[i]):
            HR[i]+=int(H2[i,j])*R[j];HJ[i]+=int(H2[i,j])*J[j]
    Er=-(a[:,None]*R-half*HR-den*J);Ei=-(a[:,None]*J-half*HJ+den*R)
    for i in range(N):Er[i,i]+=den*S
    eps=F(N*max(abs(x)+abs(y) for x,y in zip(Er.flat,Ei.flat)),den*S)
    # ||G||<=1, ||G-Ghat||<=||M Ghat-I||. No floating operations in eps.
    return R,J,eps

def tcert(R,J,eps,p,q):
    i,j=masks[p],masks[q]; val=F(4*sum(R[a,b]**2+J[a,b]**2 for a in i for b in j),S*S)
    err=4*min(len(i),len(j))*eps*(2+eps)
    return B(val-err,val+err)
R,J,eps=green_cert(muq,[F(0)]*N)
Tb=np.array([[tcert(R,J,eps,p,q) for q in range(4)] for p in range(4)],object)
Lb=np.array([[-Tb[p,q] if p!=q else sum(Tb[p,r] for r in range(4) if r!=p) for q in range(4)] for p in range(4)],object)
def solve2(M,z):
    a,b,c,d=M.flat;det=a*d-b*c;assert det.l>0;return [(d*z[0]-b*z[1])/det,(a*z[1]-c*z[0])/det]
bb=[B(F(1,2)),B(F(-1,2))]+solve2(Lb[2:,2:],[-sum(Lb[p,q]*F(1-2*q,2) for q in [0,1]) for p in [2,3]])
assert all(x.absmax()<=F(1,2) for x in bb)
# All gate profiles have u_s in [-1/2,1/2] independently. dT for a site projector.
def dcert(indices):
    Gr=R[:,indices]@R[indices,:]-J[:,indices]@J[indices,:]; Gi=R[:,indices]@J[indices,:]+J[:,indices]@R[indices,:]
    errbase=eps*(2+eps)+eps*(1+eps)**2
    out=np.empty((4,4),object)
    for p in range(4):
        for q in range(4):
            val=F(8*sum(R[i,j]*Gr[i,j]+J[i,j]*Gi[i,j] for i in masks[p] for j in masks[q]),S**3)
            err=8*min(len(masks[p]),len(masks[q]))*errbase;out[p,q]=B(val-err,val+err)
    return out

def z_from_q(Q):
    cc=solve2(Lb[2:,2:],[-Q[0],-Q[1]]);return cc[0]-cc[1]
Dall=dcert(list(range(N)))
c0=z_from_q([-sum(F(1,2)*(bb[p]*bb[p]-bb[q]*bb[q])*Dall[p,q] for q in range(4) if p!=q) for p in [2,3]])
weights=[]
for site in range(M):
    D=dcert([2*site,2*site+1]); weights.append(z_from_q([sum((bb[p]-bb[q])*D[p,q] for q in range(4) if p!=q) for p in [2,3]]))
# Absolute exact max |z| = |c0| + (1/2) sum |w_s|. Determine all signs by rational enclosure.
assert all(w.l>0 or w.h<0 for w in weights);assert c0.l>0 or c0.h<0
sign=1 if c0.l>0 else -1
site_gate=[0 if sign*w.l>0 and sign*w.h>0 else 1 for w in weights]
# Above comparison of endpoints valid also for negative sign.
optabs=sign*c0+sum((w if w.l>0 else -w)*F(1,2) for w in weights)
zopt=c0+sum(w*F(1-2*p,2) for w,p in zip(weights,site_gate))
Aopt=np.eye(4)[np.repeat(site_gate,2)]
# For exact all-cube contraction: floating row norm <1; off-block Frobenius sum <3/5.
# Avoid sqrt using simple rational upper bounds per block (ceil sqrt with isqrt).
from math import isqrt
for p in [2,3]:
    row=sum(Tb[p,q] for q in range(4));assert row.h<4
    upper=F(0)
    for q in range(4):
        if q==p:continue
        x=Tb[p,q].h/4; scale=10**8; upper+=F(isqrt((x.numerator*scale**2)//x.denominator)+1,scale)
    assert upper<F(3,5)
# Grounded inverse infinity norm <= 2 from direct drive edges.
for p in [2,3]:assert (Tb[p,0]+Tb[p,1]).l>F(1,2)
# |v|<=t/2, |E-mu|<=t/2, so ||M-M0||<=t. Row G difference <=t.
# Sum_q |Delta T| <=8*(3/5)t+12t^2;
# directional derivative row sum <=16*(3/5+3t)*(1+t) for unit infinity direction.
t=F(1,100)
Jerr=2*(8*F(3,5)*t+12*t*t)+16*t*(F(3,5)+3*t)*(1+t)
qcontract=2*Jerr;assert qcontract<F(1,2)
# Finite-bias solution (root from numerical quadrature) for both optimal gate and original A1.
# Exact rational Simpson quadrature, each point certified by Green residual. Error <= len^5*max|T''''|/(180 n^4).
# 4*5!*r_p=3840, since gamma=2, ||G||<=1, p is floating (8 orbitals).
def finite_cert(A,gate,t):
    vv=[]; bounds=[]; centers=[]
    for ts in [t,-t]:
        tf=float(ts);rt=root(lambda f:currents(np.r_[tf*vdrive,f],A)[2:],tf*b[2:],tol=1e-11)
        assert np.max(abs(rt.fun))<1e-12
        v=[ts/2,-ts/2]+[F(round(x*Sq),Sq) for x in rt.x]
        assert all(abs(x)<=abs(ts)/2 for x in v)
        U=[v[p] for p in gate]; maxres=F(0);n=8
        for p in [2,3]:
            cur=B(0)
            for q in range(4):
                if q==p:continue
                length=v[p]-v[q]; accum=B(0)
                for k in range(n+1):
                    rr,jj,ee=green_cert(muq+v[q]+F(k,n)*length,U)
                    accum+=tcert(rr,jj,ee,p,q)*(1 if k in [0,n] else 4 if k%2 else 2)
                error=abs(length)**5*3840/(180*n**4)
                cur+=length*accum/(3*n)+B(-error,error)
            maxres=max(maxres,cur.absmax())
        # Strong perturbation of L, and segment to existing solution stays in cube.
        radius=2*maxres/(1-qcontract)
        vv.append(v[2]-v[3]);bounds.append(2*radius);centers.append({"v":[str(x) for x in v],"current_residual_upper":str(maxres),"probe_error_upper":str(2*radius)})
    even=B((vv[0]+vv[1])/2-(bounds[0]+bounds[1])/2,(vv[0]+vv[1])/2+(bounds[0]+bounds[1])/2)
    return even, bounds, centers
out={'equilibrium_inverse_error':str(eps),'offset':c0.out(),'optimal_abs_quadratic':optabs.out(),'signed_optimal_quadratic':zopt.out(),'contraction_factor_upper':str(qcontract),'site_gate':site_gate,'weights':[w.out() for w in weights]}
print('global optimum',optabs.out()['decimal'],'offset',c0.out()['decimal'],'site counts',site_gate.count(0),site_gate.count(1),'contraction',float(qcontract),flush=True)
for name,A,gate in [('original',A1,labels),('optimal',Aopt,np.repeat(site_gate,2))]:
    even,errors,centers=finite_cert(A,gate,t); out[name+'_finite_even']=even.out();out[name+'_difference_errors']=[str(e) for e in errors];out[name+'_centers']=centers;print(name,'finite even voltage',even.out()['decimal'],'error on differences',[float(e) for e in errors],flush=True)
assert optabs.l>F('0.3315384103') and optabs.h<F('0.3315384130')
assert F(out['original_finite_even']['lower'])>F('7.46837687e-7') and F(out['original_finite_even']['upper'])<F('7.46838943e-7')
assert F(out['optimal_finite_even']['lower'])>F('-3.315340589e-5') and F(out['optimal_finite_even']['upper'])<F('-3.3153404662e-5')
with open(P/'device_certificate_v7.json' ,'w') as f:json.dump(out,f,indent=2)
with open(P/'gate_weights_v7.csv','w') as f:
    w=csv.writer(f);w.writerow(['x','y','z','weight_lo','weight_hi','gate_terminal']);w.writerows([(*s,float(a.l),float(a.h),p) for s,a,p in zip(sites,weights,site_gate)])
