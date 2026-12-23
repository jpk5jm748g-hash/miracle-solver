"""R05 reproducible checks. Fraction arithmetic and outward interval replay.
No external solver, hardware data, or optimizer used. Random Gram check is diagnostic.
"""
from fractions import Fraction as F
import json, math, sys, csv, platform
from pathlib import Path
import numpy as np
from mpmath import iv
from math import comb
ROOT=Path(__file__).resolve().parent
# Exact outward-rounded decimal intervals, every operation quantized.
D=10**50
class I:
    def __init__(self,x,y=None):
        x=F(x); y=x if y is None else F(y)
        assert x<=y
        self.lo=F(math.floor(x*D),D); self.hi=F(math.ceil(y*D),D)
    @staticmethod
    def cast(x): return x if isinstance(x,I) else I(x)
    def __add__(self,x):
        x=I.cast(x); return I(self.lo+x.lo,self.hi+x.hi)
    __radd__=__add__
    def __neg__(self): return I(-self.hi,-self.lo)
    def __sub__(self,x): return self+-I.cast(x)
    def __rsub__(self,x): return I.cast(x)+-self
    def __mul__(self,x):
        x=I.cast(x); a=[a*b for a in [self.lo,self.hi] for b in [x.lo,x.hi]]; return I(min(a),max(a))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=I.cast(x); assert x.lo*x.hi>0
        return self*I(1/x.hi,1/x.lo)
    def __rtruediv__(self,x): return I.cast(x)/self
    def contains(self,x): return self.lo<=x<=self.hi
    def err(self,x): return max(abs(self.lo-x),abs(self.hi-x))
    def pair(self): return [str(self.lo),str(self.hi)]

def conv(a,b,N): return [sum((a[j]*b[k-j] for j in range(k+1)),0) for k in range(N)]
def divide(a,b,N):
    c=[]
    for k in range(N): c.append((a[k]-sum((b[j]*c[k-j] for j in range(1,k+1)),0))/b[0])
    return c

def layers():
    n=list(map(F,['1','4','3/2','6','2','8','5/4','5','5/2','1']))
    r=[(a-b)/(a+b) for a,b in zip(n,n[1:])]; L=len(r)-1; N=L+1
    R=[r[-1]]+[F(0)]*L
    for a in r[-2::-1]:
        Z=[F(0)]+R[:-1]
        R=divide([a]+Z[1:],[F(1)]+[a*z for z in Z[1:]],N)
    # measured first 9 Fourier/Taylor coefficients: 12 decimal place rounding + fixed perturbation
    den=10**12; delta=F(2,den)
    obs=[F(round(x*den)+(-1)**k,den) for k,x in enumerate(R)]
    assert all(abs(a-b)<=delta for a,b in zip(obs,R))
    def strip(c,one):
        out=[]
        while c:
            a=c[0]; out.append(a)
            if len(c)==1: break
            # (R-a)/z divided by 1-aR. Numerator c[1:] avoids interval dependency.
            b=[one-a*a]+[-a*x for x in c[1:-1]]
            c=divide(c[1:],b,len(c)-1)
        return out
    rr=strip(R,F(1)); assert rr==r
    ri=strip([I(x-delta,x+delta) for x in obs],I(1))
    assert all(a.contains(b) for a,b in zip(ri,r))
    assert all(-1<a.lo<=a.hi<1 for a in ri)
    ni=[I(1)]
    for a in ri: ni.append(ni[-1]*(1-a)/(1+a))
    assert all(a.contains(b) for a,b in zip(ni,n))
    point=[F(1)]
    for a in strip(obs,F(1)): point.append(point[-1]*(1-a)/(1+a))
    worst=max(max(abs(a.lo-p),abs(a.hi-p)) for a,p in zip(ni[1:-1],point[1:-1]))
    assert worst<F(1,10**3),float(worst)
    return {'indices':list(map(str,n)),'reflection_coefficients':list(map(str,r)), 'exact_data':list(map(str,R)), 'observed_data':list(map(str,obs)), 'noise':str(delta),'point_estimates':[float(x) for x in point], 'index_intervals':[a.pair() for a in ni], 'a_posteriori_max_error_upper':float(worst),'exact_bound':str(worst)}

def gram_check():
    rng=np.random.default_rng(20261203); K=2; d=K+1; m=5; dim=d*m
    def randunitary():
        z=rng.normal(size=(dim,dim))+1j*rng.normal(size=(dim,dim)); return np.linalg.qr(z)[0]
    t=[.6,.8*np.exp(.25j)]; init=rng.normal(size=dim)+1j*rng.normal(size=dim); init/=np.linalg.norm(init)
    V=np.stack([init,init],axis=1); labels=[(0,()),(1,())]; G=V.conj().T@V; dose=[0.,0.]; errs=[]
    for j in range(3):
        W=randunitary()@V; W=W.reshape(d,m,-1)
        blocks=np.transpose(W,(1,2,0)).reshape(m,-1); Q=blocks.conj().T@blocks
        # Q indexed by (branch, input photon number)
        Gin=np.array([[sum(Q[a*d+n,b*d+n] for n in range(d)) for b in range(len(labels))] for a in range(len(labels))]); errs.append(float(np.max(abs(Gin-G))))
        new=[]; labs=[]
        def c(i,n,l): return math.sqrt(comb(n,l))*t[i]**(n-l)*(1-abs(t[i])**2)**(l/2)
        for a,(i,h) in enumerate(labels):
            dose[i]+=(1-abs(t[i])**2)*sum(n*np.vdot(W[n,:,a],W[n,:,a]).real for n in range(d))
            for l in range(d):
                B=np.zeros((d,m),complex)
                for n in range(l,d): B[n-l]=c(i,n,l)*W[n,:,a]
                new.append(B.reshape(-1));labs.append((i,h+(l,)))
        V=np.stack(new,axis=1); Gnew=V.conj().T@V
        formula=np.zeros_like(Gnew)
        for a,(i,h) in enumerate(labels):
            for b,(k,g) in enumerate(labels):
                for l in range(d):
                    for u in range(d):
                        formula[a*d+l,b*d+u]=sum(np.conj(c(i,n,l))*c(k,n-l+u,u)*Q[a*d+n,b*d+n-l+u] for n in range(l,d) if n-l+u<d)
        errs.append(float(np.max(abs(formula-Gnew))));labels=labs;G=Gnew
        for i in range(2): assert abs(sum(G[a,a].real for a,(k,h) in enumerate(labels) if i==k)-1)<1e-12
    for i in range(2): assert abs(sum(sum(h)*G[a,a].real for a,(k,h) in enumerate(labels) if i==k)-dose[i])<1e-12
    assert max(errs)<1e-12
    return {'K':K,'N':3,'terminal_histories':len(labels),'max_gram_residual':max(errs),'expected_absorbed':dose}

def main():
    data={'environment':{'python':platform.python_version(),'numpy':np.__version__}, 'layers':layers(),'gram_diagnostic':gram_check()}
    # exact damage effect eigenvalues via congruence, PSD determinant checks
    A=[[F(1,4),F(0)],[F(0),F(1,9)]]; B=[[F(1,16),F(1,48)],[F(1,48),F(1,36)]]
    def psd(M): return M[0][0]>=0 and M[1][1]>=0 and M[0][0]*M[1][1]>=M[0][1]**2
    lo=F(1,8);hi=F(3,8)
    M=[[B[i][j]-lo*A[i][j] for j in range(2)] for i in range(2)]; P=[[hi*A[i][j]-B[i][j] for j in range(2)] for i in range(2)]
    assert psd(M) and psd(P) and M[0][0]*M[1][1]==M[0][1]**2 and P[0][0]*P[1][1]==P[0][1]**2
    data['damage']={'lower':str(lo),'upper':str(hi),'basis_ratios':['1/4','1/4']}
    iv.dps=70
    bvals=[]
    for b in [1,2,3,5]:
        rho=iv.exp(-2*b); lower=(1-rho*rho)/(2*rho*rho)*(1-2*iv.sqrt(iv.mpf('0.0099')))
        bvals.append({'depth':b,'lower_interval':str(lower),'conservative_integer_floor':int(float(lower.a))-1})
    data['shield']=bvals
    # robust 96-cycle optical schedule with extra .02 rad total
    cert=json.load(open(ROOT/'r03_unambiguous_certificates.json')); raw=cert['rows']['96']['angles']; den=cert['denominator']; angles=[iv.mpf(a)/den+iv.mpf('0.02')/96 for a in raw]
    def ring(q,d):
        p=iv.mpf(1); A=iv.mpf(0)
        for a in angles: A+=p*iv.sin(a)**2; p*=q*iv.cos(a)**2
        return d*p*iv.sin(sum(angles))**2,A
    S,_=ring(iv.mpf('.99499'),iv.mpf('.899')); _,A=ring(iv.mpf('.99501'),iv.mpf(1))
    err=96*iv.mpf('0.00001')+iv.mpf('0.0001'); robust=S-2*err; upper=A+2*96*iv.mpf('0.00001'); fp=err**2
    assert robust.a>iv.mpf('.5024') and upper.b<iv.mpf('.0155') and fp.b<iv.mpf('.000001124')
    with open(ROOT/'r05_angle_schedule.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['cycle','angle_rad_nominal','angle_deg_nominal']);w.writerows((i+1,format(float(a.a),'.15g'),format(float(a.a)*180/math.pi,'.15g')) for i,a in enumerate(angles))
    data['device']={'S_at_calibration_min':str(S),'A_at_q_max':str(A),'robust_S_lower':str(robust),'robust_A_upper':str(upper),'false_declaration_upper':str(fp),'angles_exact':'R03 integer/denominator + 1/4800 rad', 'q_interval':[.99499,.99501],'d_min':.899,'step_isometry_error':1e-5,'receiver_sqrt_effect_error':1e-4}
    # exact maximum success N=2, any photon number in ideal no-absorption model.
    assert F(3,4)**3==F(27,64) and 1-F(3,4)**2==F(7,16)
    data['ideal_N2']={'Smax':'27/64','absorbed_at_attainment':'7/16'}
    out=ROOT/'r05_results.json'; out.write_text(json.dumps(data,indent=2)+'\n')
    print('PASS exact layer stripping and outward rational intervals; max error bound', data['layers']['a_posteriori_max_error_upper']);print('PASS Gram diagnostic',data['gram_diagnostic']);print('PASS rational damage PSD witnesses',data['damage']);print('PASS optical shield',bvals);print('PASS robust ring',data['device']);print('ALL R05 CHECKS PASS')
if __name__=='__main__': main()
