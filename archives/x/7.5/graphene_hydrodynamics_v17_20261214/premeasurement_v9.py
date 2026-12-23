"""V9: independent checks of compact two-band RPA, exact layer and memory.
All RPA numbers are dimensionless floating-point quadrature, not interval or SI data.
"""
import math, json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.special import expit, roots_legendre
from scipy.integrate import quad
from scipy.linalg import expm

out={}
rng=np.random.default_rng(20261127)
# Independent differentiation of the elliptic coordinates and spinor geometry.
maxj=maxo=0.
for _ in range(2000):
    q=rng.uniform(.3,2); s=q+rng.uniform(.1,4); d=q*rng.uniform(-.95,.95)
    x=s*d/(2*q); y=math.sqrt((s*s-q*q)*(q*q-d*d))/(2*q)
    J=np.array([[d/(2*q),s/(2*q)],[s*y/(s*s-q*q),-d*y/(q*q-d*d)]])
    expected=(s*s-d*d)/(2*math.sqrt(s*s-q*q)*math.sqrt(q*q-d*d))
    maxj=max(maxj,abs(2*abs(np.linalg.det(J))/expected-1))
    p=np.array([x-q/2,y]); pp=np.array([x+q/2,y]); cos=p@pp/(np.linalg.norm(p)*np.linalg.norm(pp))
    maxo=max(maxo,abs((1+cos)/2-(s*s-q*q)/(s*s-d*d)),abs((1-cos)/2-(q*q-d*d)/(s*s-d*d)))
assert maxj<1e-12 and maxo<1e-12
out['ellipse']={'cases':2000,'max_relative_jacobian_error':maxj,'max_overlap_error':maxo}

# Finite cutoff two-band spectral density with endpoint changes of variables.
Lambda=3.; beta=1.; mu=.3; g=4.; Cg=g/(2*math.pi)**2
occupation=lambda t:expit(-beta*(t-mu))
def calc(n):
    xs,ws=roots_legendre(n); x=(xs+1)/2; w=ws/2
    def spec_weight(q,t,side,L):
        # returns S(q,t) * |dt/du|, cancelling sqrt(|t-q|) algebraically
        if side==-1:
            D=2*Lambda-t-q
            s=q+D*x*x
            A=occupation((s-t)/2)-occupation((s+t)/2)+occupation(-(s+t)/2)-occupation(-(s-t)/2)
            return Cg*np.dot(w,np.sqrt((s-q)*(s+q))*A*2*D*x)*math.sqrt(L/(q+t))
        dm=min(q,2*Lambda-t); am=math.asin(dm/q)
        th=am*xs; d=q*np.sin(th)
        val=occupation(-(t-d)/2)-occupation((t+d)/2)
        return Cg*am*np.dot(ws,(q*np.cos(th))**2*val)*math.sqrt(L/(q+t))
    def pol(q,E,G):
        # exact spectral pairing; smooth away from the cone, whose singularity
        # is cancelled by the quadratic changes of variables in t.
        def kernel(t):return 1/complex(E-t,G)-1/complex(E+t,G)
        def integrate_side(side):
            L=q if side==-1 else 2*Lambda-q
            def z(u):
                # quadrature never calls endpoints
                t=q+side*L*u*u
                return spec_weight(q,t,side,L)*kernel(t)
            points=[]
            if side*(E-q)>0 and abs(E-q)<L: points.append(math.sqrt(abs(E-q)/L))
            if side==1 and q<2*Lambda-q<2*Lambda: points.append(math.sqrt((2*Lambda-2*q)/L))
            points=sorted(set(p for p in points if 0<p<1))
            return complex(quad(lambda u:z(u).real,0,1,epsabs=2e-9,epsrel=2e-9,points=points,limit=300)[0],quad(lambda u:z(u).imag,0,1,epsabs=2e-9,epsrel=2e-9,points=points,limit=300)[0])
        P=integrate_side(-1)+integrate_side(1)
        V=-math.expm1(-q)/q
        W=V/(1-V*P)
        return P,W
    rows=[]
    for G in [1e-2,1e-3,1e-4,1e-5]:
        q=1.
        for ratio in [-1.,0.,1.]:
            E=q+ratio*G
            P,W=pol(q,E,G)
            assert P.imag<0
            rows.append({'Gamma':G,'E':E,'relative_shift':ratio,'Pi_re':P.real,'Pi_im':P.imag,'W2':abs(W)**2,'W2_over_Gamma':abs(W)**2/G})
    # Static response and paired frequency oddness from formulas.
    P,W=pol(1.,0.,.001)
    assert abs(P.imag)<1e-12 and P.real<0 and W.real>0
    return rows, {'Pi_static':P.real,'W_static':W.real}
rows32, stat32=calc(32); rows64, stat64=calc(64)
rel=max(abs(a['W2']/b['W2']-1) for a,b in zip(rows32,rows64))
assert rel<1e-6
for ratio in [-1.,0.,1.]:
    vals=[r['W2'] for r in rows64 if r['relative_shift']==ratio]
    assert all(x>y for x,y in zip(vals,vals[1:]))
out['two_band']={'cutoff':Lambda,'beta':beta,'mu':mu,'q':1.,'rows':rows64,'static':stat64,'max_relative_W2_grid_change':rel}

# Rational discrete-ordinate half-space solution.
a,b,wa,wb,k=F(1,3),F(2,3),F(20,27),F(7,27),F(2)
v=[a,-a,b,-b]; w=[wa/2,wa/2,wb/2,wb/2]
h=[1/(1-k*z) for z in v]; m2=sum(t*z*z for t,z in zip(w,v))
assert m2==F(16,81) and sum(t*z for t,z in zip(w,h))==1
assert sum(t*z*u for t,z,u in zip(w,v,h))==0
layer=[]
for c in [F(1),F(1,2),F(1,4)]:
    fc=lambda z:1/(1-k*z)-(1-c)/(1+k*z)
    A=(2-c)*(a-b)/(fc(a)-fc(b)); ell=(2-c)/c*(b*fc(a)-a*fc(b))/(fc(a)-fc(b))
    g0=[ell-z+A*u for z,u in zip(v,h)]
    assert g0[0]==(1-c)*g0[1] and g0[2]==(1-c)*g0[3]
    assert sum(t*z*y for t,z,y in zip(w,v,g0))==-m2
    assert (2-c)*a/c<ell<(2-c)*b/c
    for i in range(4):assert (1-k*v[i])*h[i]==1
    layer.append({'c':str(c),'A':str(A),'ell':str(ell),'trace':list(map(str,g0)),'layer_sup_bound_at_wall':str(abs(A)*max(map(abs,h)))})
out['layer']={'kappa':str(k),'m2':str(m2),'rows':layer}
assert layer[1]['ell']=='67/46' and layer[1]['A']=='-35/414'

# K(s)=-exp(-s), M=-1. Exact 2x2 population/auxiliary linear dynamics.
T=2.; tau=np.linspace(0,T,301); mem=[]
for lam in [.2,.1,.05,.025]:
    # p'' + p' + lambda^2 p=0, p'(0)=0. Equivalent matrix exponential.
    M=np.array([[0.,-lam**2],[1.,-1.]])
    p=np.array([(expm(M*(t/lam**2))@np.array([1.,0.]))[0] for t in tau])
    err=float(np.max(abs(p-np.exp(-tau)))); bound=math.exp(T)*lam**2*(1+T)
    assert err<=bound and np.max(abs(p))<=1+1e-12
    mem.append({'lambda':lam,'max_grid_error':err,'analytic_bound':bound})
out['memory']={'T':T,'M0':1.,'M1':1.,'rows':mem}
# Resonant finite volume: two sequences exactly defined by pi phases.
seq=[]
for j in [10,100,1000,10000]:
    l1=1/(j*math.pi); l2=1/((j+.5)*math.pi)
    p1=math.sin(1/l1)**2;p2=math.sin(1/l2)**2
    assert p1<1e-18 and abs(p2-1)<1e-12
    seq.append({'j':j,'lambda_zero':l1,'lambda_one':l2,'P2_zero':p1,'P2_one':p2})
out['resonant_pair']=seq
Path('premeasurement_v9.json').write_text(json.dumps(out,indent=2)+'\n')
# Compact table for paper; all significant digits shown are illustrative.
with open('v9_results.tex','w') as f:
    f.write(r'\begin{table}[ht]\centering\small'+'\n'+r'\caption{Compact two-band example ($q=1$, $\Lambda=3$, $\beta=1$, $\mu=0.3$, $g=4$). Dimensionless ordinary quadrature at $E=q$; no SI or interval claim.}\label{tab:v9screen}'+'\n'+r'\begin{tabular}{rrr}\toprule $\Gamma$ & $|W_\Gamma|^2$ & $|W_\Gamma|^2/\Gamma$ \\\midrule'+'\n')
    for row in rows64:
        if row['relative_shift']==0:f.write(f"{row['Gamma']:.0e} & {row['W2']:.8g} & {row['W2_over_Gamma']:.8g} \\\\\n")
    f.write(r'\bottomrule\end{tabular}\end{table}'+'\n')
    f.write(r'\begin{table}[ht]\centering\small\caption{Exact four-ordinate slip and scalar memory verification. The memory errors are maxima over a 301-point grid; the upper bounds hold throughout the time interval.}\label{tab:v9layer}'+'\n'+r'\begin{tabular}{rrr}\toprule $c$ & $A$ & $\ell$ \\\midrule'+'\n')
    for r in layer:f.write(f"{r['c']} & {r['A']} & {r['ell']} \\\\\n")
    f.write(r'\midrule $\lambda$ & Grid error & Analytic upper bound \\\midrule'+'\n')
    for r in mem:f.write(f"{r['lambda']:.3g} & {r['max_grid_error']:.6g} & {r['analytic_bound']:.6g} \\\\\n")
    f.write(r'\bottomrule\end{tabular}\end{table}'+'\n')
print(json.dumps(out,indent=2))
