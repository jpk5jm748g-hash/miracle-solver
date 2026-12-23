#!/usr/bin/env python3
"""Least residual trial proposal; exact rational continuum certificates; contact and Araki-Sucher bounds."""
from hylleraas_cert import *
from gaussian_helium import root
from scipy.special import roots_laguerre, roots_legendre
from scipy.linalg import svd, eigh
import mpmath as mp
mp.mp.dps=40

def trial_cert(ex,co,M=None):
    f=sum(int(v)*ss**i*uu**j*tt**k for (i,j,k),v in zip(ex,co)); fp=dict_poly(f)
    pn=Hnum(f)
    if M:
        d1=lambda h:sp.diff(h,ss)+sp.diff(h,tt)-zeta*h
        d2=lambda h:sp.diff(h,ss)-sp.diff(h,tt)-zeta*h
        pn-= (w*(d1(d1(f))+d2(d2(f)))+uu*(r1*r1+r2*r2-uu*uu)*d1(d2(f))+2*r2*uu*d1(f)+2*r1*uu*d2(f))/(2*M)
    p=dict_poly(pn); den=I(pmul(pmul(fp,fp),dict_poly(w))); e=I(pmul(fp,p))/den
    q=scale(norm_h2(p),1/den); v=q[1]-e*e; assert v>=0 and e<F(-5,2)
    lower=e-v/(F(-5,2)-e)
    return f,fp,den,e,v,lower

def roundup(x,d=12): return math.ceil(x*10**d)/10**d

def proposal(degree, M=None):
    ex=[(i,j,k) for i in range(degree+1) for j in range(degree-i+1) for k in range(0,degree-i-j+1,2)]
    # weighted quadrature merely proposes coefficients; exact certificate below is independent.
    s0,ws=roots_laguerre(28); x0,wx=roots_legendre(22); z0,wz=roots_legendre(22)
    s0=s0/4; x0=(x0+1)/2; wx=wx/2
    s,x,z=np.meshgrid(s0,x0,z0,indexing='ij'); u=s*x; t=u*z
    W=(s*s-t*t)*u/4
    wt=np.sqrt((ws[:,None,None]/4)*wx[None,:,None]*wz[None,None,:]*s*u*W).ravel(); s=s.ravel();u=u.ravel();t=t.ravel();W=W.ravel()
    p=[];hp=[]
    for i,j,k in ex:
        g=ss**i*uu**j*tt**k
        hn=Hnum(g)
        if M:
            d1=lambda h:sp.diff(h,ss)+sp.diff(h,tt)-zeta*h
            d2=lambda h:sp.diff(h,ss)-sp.diff(h,tt)-zeta*h
            hn-= (w*(d1(d1(g))+d2(d2(g)))+uu*(r1*r1+r2*r2-uu*uu)*d1(d2(g))+2*r2*uu*d1(g)+2*r1*uu*d2(g))/(2*M)
        p.append(wt*s**i*u**j*t**k)
        hp.append(wt*np.broadcast_to(sp.lambdify((ss,uu,tt),hn,'numpy')(s,u,t),s.shape)/W)
    A=np.array(p).T; B=np.array(hp).T; norm=np.linalg.norm(A,axis=0); A/=norm;B/=norm
    # QR/SVD of the actual weighted samples (not squared overlap) limits loss of precision.
    _,sing,Vt=svd(A,full_matrices=False); good=sing>1e-9; X=Vt[good,:].T/sing[good]
    E=-2.9037243771 if M is None else -2.9033045577
    AX=A@X;BX=B@X
    _,d,Vt2=svd(BX-E*AX,full_matrices=False); vec=(X@Vt2[-1])/norm;vec/=max(abs(vec));co=[int(round(z*10**21)) for z in vec]
    return ex,co,int(sum(good)),float(d[-1]**2)

def araki(fp,den):
    # Radial pair probability / u^2 = exp(-4u)*G(u), so finite part is polynomial moments.
    p=pmul(pmul(fp,fp),dict_poly(w)); G={}
    a=2*zeta
    for (i,j,k),c in p.items():
        if k%2:continue
        for l in range(i+1):
            m=j+k-1+l;assert m>=0
            G[m]=G.get(m,F(0))+2*c*math.factorial(i)/(F(k+1)*math.factorial(l)*a**(i-l+1)*den)
    assert G[0]>=0
    R=sum((v*math.factorial(m-1)/a**m for m,v in G.items() if m),F(0))
    AS=add((R,R),scale((ln2_lo,ln2_hi),-2*G[0]))
    cEE=scale(inv(PI),G[0]/4)
    return AS,cEE

def contacts(f,den):
    r=sp.symbols('r');p=f.subs({ss:r,uu:r,tt:-r})
    a=sum((F(v)*math.factorial(k+2)/(2*zeta)**(k+3) for (k,),v in sp.Poly(sp.expand(p*p),r).terms()),F(0))/den
    return scale(inv(PI),a)

# Exact rational upper bound on ||phi-psi||, graph norm, and contact/finite part errors.
def graph_bounds(e,v,lower,cN,cEE,AS):
    # dyadic/rational roots (root() from gaussian_helium bounds sqrt)
    r=root(v)[1]; gap=F(-5,2)-e
    a=root(2*v)[1]/gap; b=r+abs(e)*a+(e-lower)
    c=F(10) # ||Vf|| <= 10 sqrt(||Tf|| ||f||), Z=2
    X=((c*root(a)[1]+root(c*c*a+4*b)[1])/2)**2
    # choose integer lambda rational, not optimal required. choose lambda=8.
    lam=F(8); den=root(8*PI[0]*lam)[0]
    def delta_trace(mult): return (mult*X+lam*lam*a)/den
    def true_contact(C,d):
        return max(F(0),root(C[0])[0]-d)**2,(root(C[1])[1]+d)**2
    # sup norm of phi trace bounded via its H graph norm. Choose lambda=4 for trial.
    # ||H phi|| <= |e|+r, ||phi||=1; exact graph bound on T phi.
    Xp=((c+root(c*c+4*(abs(e)+r))[1])/2)**2
    # For difference, physical x=r1-r2, Delta_x <= T. phi trace sup with lambda=8.
    A_d=delta_trace(1); A_p=(Xp+lam*lam)/den
    sqrt4pi=root(4*PI[0])[0];B_d=X/sqrt4pi;B_p=Xp/sqrt4pi
    # AS(psi,psi)-AS(phi,phi) = 2AS(phi,delta)+AS(delta,delta); |gamma|<1.
    def asbound(A,B,C,D,normprod):return 8*PI[1]*(B*C+A*D)+normprod+4*PI[1]*A*C
    ASerr=2*asbound(A_p,B_p,A_d,B_d,a)+asbound(A_d,B_d,A_d,B_d,a*a)
    return {'L2_distance_upper':float(a),'kinetic_graph_distance_upper_Ha':float(X),'nuclear_contact_exact_state_interval':list(map(float,true_contact(cN,delta_trace(2)))),'pair_contact_exact_state_interval':list(map(float,true_contact(cEE,delta_trace(1)))),'AS_exact_state_interval':list(map(float,add(AS,(-ASerr,ASerr)))),'AS_error_upper':float(ASerr),'outward_exact_report':{'nuclear_contact':list(map(str,[floor12(true_contact(cN,delta_trace(2))[0]),ceil12(true_contact(cN,delta_trace(2))[1])])),'pair_contact':list(map(str,[floor12(true_contact(cEE,delta_trace(1))[0]),ceil12(true_contact(cEE,delta_trace(1))[1])])),'Araki_Sucher':list(map(str,[floor12(AS[0]-ASerr),ceil12(AS[1]+ASerr)]))},'scope':'fixed nucleus only; decimal display rounded nearest; outward rational intervals supplied; broad, not precision QED'}

def run(degree):
    rec=json.loads(Path('hylleraas_results.json').read_text())[-1]
    ex0=[tuple(x) for x in rec['exponents_s_u_t']];co0=rec['coefficients_integer_common_scale_irrelevant']
    out=[]
    for M in [None,F('7294.29954171')]:
        ex,co,rank,prop=proposal(degree,M)
        f,fp,den,e,v,L=trial_cert(ex,co,M)
        _,_,_,e0,v0,L0=trial_cert(ex0,co0,M)
        Lbest=max(L,L0);Ubest=min(e,e0)
        AS,cEE=araki(fp,den);cN=contacts(f,den)
        r={'mass':str(M) if M else 'infinite','degree':degree,'terms':len(ex),'rank':rank,'proposal_residual2':prop,'trial_rayleigh':str(e),'variance_upper':str(ceil12(v)),'raw_trial_interval':[str(floor12(L)),str(ceil12(e))],'best_interval':[str(floor12(Lbest)),str(ceil12(Ubest))],'best_interval_decimal':list(map(float,[floor12(Lbest),ceil12(Ubest)])),'AS_trial':list(map(float,AS)),'pair_contact_trial':list(map(float,cEE)),'nuclear_contact_trial':list(map(float,cN)),'exponents':ex,'coefficients':co}
        if M is None:r['graph_bounds']=graph_bounds(e,v,L,cN,cEE,AS)
        out.append(r);Path('helium_r02_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:r[k] for k in ['mass','terms','rank','proposal_residual2','best_interval_decimal','AS_trial','pair_contact_trial','nuclear_contact_trial']},flush=True)
if __name__=='__main__':run(int(__import__('sys').argv[1]) if len(__import__('sys').argv)>1 else 8)
