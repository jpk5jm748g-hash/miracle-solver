"""V7 local checks, not validated device simulations or interval root enclosures."""
import json, platform, sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import numpy as np
import scipy
from scipy.constants import c, m_e, e, hbar, epsilon_0
from scipy.special import iv, jv, yv
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp
from scipy.sparse import csr_matrix, eye, kron, diags
from scipy.sparse.linalg import expm_multiply
import mpmath as mp
BASE=Path(__file__).resolve().parent

def geometry(K, a=0.3e-6, n=2.5):
    # analytic Maxwell eigenfunction, numerical root and quadrature only
    mp.mp.dps=55
    mc2=mp.mpf(str(m_e))*mp.mpf(str(c))**2/mp.mpf(str(e))
    pp=lambda K:mp.sqrt(K*(K+2*mc2))
    P=pp(K); P1=pp(K-1); Q=P-P1
    q=float(Q*mp.mpf(str(e))/(mp.mpf(str(c))*mp.mpf(str(hbar))))
    delta=mp.sqrt(mc2**2+(P-2*Q)**2)-mc2-K+2
    w=e/hbar; k=w/c; v=float(c*P/(mc2+K)); alpha=np.sqrt(q*q-k*k); beta=np.sqrt(n*n*k*k-q*q)
    V=lambda r:iv(0,alpha*r); Vp=lambda r:alpha*iv(1,alpha*r)
    R_a=V(a); Rp_a=-beta**2/(n*n*alpha**2)*Vp(a)
    C,D=np.linalg.solve([[jv(0,beta*a),yv(0,beta*a)],[-beta*jv(1,beta*a),-beta*yv(1,beta*a)]],[R_a,Rp_a])
    R=lambda r:C*jv(0,beta*r)+D*yv(0,beta*r)
    Rp=lambda r:-beta*(C*jv(1,beta*r)+D*yv(1,beta*r))
    grid=np.linspace(a,a+10*np.pi/beta,2000)
    i=next(i for i in range(len(grid)-1) if R(grid[i])*R(grid[i+1])<0)
    b=brentq(R,grid[i],grid[i+1],xtol=1e-18)
    integ=lambda f,l,u:quad(f,l,u,epsabs=1e-27,epsrel=1e-11)[0]
    J0=integ(lambda r:r*(V(r)**2+(q/alpha**2*Vp(r))**2),0,a)
    J1=n*n*integ(lambda r:r*(R(r)**2+(q/beta**2*Rp(r))**2),a,b)
    J=J0+J1
    # integrated magnetic and electric energies equal for an eigenmode
    JH=k*k*(integ(lambda r:r*(Vp(r)/alpha**2)**2,0,a)+n**4*integ(lambda r:r*(Rp(r)/beta**2)**2,a,b))
    assert abs(JH/J-1)<1e-9
    s0=float(P/(2*mc2+K)); s1=float(P1/(2*mc2+K-1)); vel=c*(s0+s1)/np.sqrt((1+s0*s0)*(1+s1*s1))
    CE=np.sqrt(hbar*w/(2*epsilon_0*np.pi*J)); Cg=e*vel*CE/(2*hbar*w)
    Lstar=(np.pi*v/(2*Cg))**2; M=max(1,round(Lstar*q/np.pi)); L=M*np.pi/q; g=Cg/np.sqrt(L); T=L/v
    dg=float(delta)*e/hbar; sig=np.sqrt(hbar*T/(2*m_e*(1+K/float(mc2))))
    assert abs(R(a)-V(a))<1e-10 and abs((Rp(a)/beta**2*n*n+Vp(a)/alpha**2)*alpha)<1e-9 and abs(R(b))<1e-8
    amin=np.sqrt(np.pi*hbar*16/(4*m_e*(1+K/float(mc2))*dg*.01))
    C=e*c/(2*hbar*w)*np.sqrt(8*w*m_e*(1+K/float(mc2))/(3*epsilon_0*np.pi*v*16))
    cap=C/iv(0,alpha*amin/2)
    assert cap<np.pi/2
    return dict(necessary_bore_m=amin,unguided_area_upper=cap,bessel_argument_at_min=alpha*amin/2,area_bound_prefactor=C,K_eV=K,photon_eV=1,n=n,a_m=a,b_m=b,q_per_m=q,phase_index=q/k,L_m=L,longitudinal_index=M,transit_s=T,g_rad_per_s=g,detuning_rad_per_s=dg,g_over_delta=g/dg,sigma_m=sig,a_over_sigma=a/sig,pulse_area=g*T,Q_for_kappaT_point01=w*T/.01,mode_integral_m2=J,energy_equipartition_relative_residual=abs(JH/J-1),outer_Ez_residual=abs(R(b)),joint_screen=bool(g/dg<=.01 and a/sig>=4))

def guided_screen(row,B=1.):
    # ideal guide, longitudinal direct-mode screens only; no common material verification
    a,b,q,w,v=row['a_m'],row['b_m'],row['q_per_m'],e/hbar,c/row['phase_index']
    K=row['K_eV']; n=row['n']; sigma=np.sqrt(hbar/(2*e*B)); alpha=np.sqrt(q*q-(w/c)**2)
    overlap=quad(lambda x:x*np.exp(-x*x/2)*iv(0,alpha*sigma*x),0,a/sigma,epsabs=1e-12)[0]
    L0=row['L_m']/overlap**2; M=max(1,round(L0*q/np.pi)); L=M*np.pi/q
    g=row['g_rad_per_s']*overlap*np.sqrt(row['L_m']/L)
    # exact momentum transfer used for v, rather than approximate phase velocity
    mc2=mp.mpf(str(m_e))*mp.mpf(str(c))**2/mp.mpf(str(e)); P=mp.sqrt(K*(K+2*mc2)); v=float(c*P/(mc2+K))
    def profile(x,qj):
        kj=w*x/c; al=np.sqrt(qj*qj-kj*kj); be=np.sqrt(n*n*kj*kj-qj*qj)
        V=iv(0,al*a); Vp=al*iv(1,al*a); rp=-be*be/(n*n*al*al)*Vp
        C,D=np.linalg.solve([[jv(0,be*a),yv(0,be*a)],[-be*jv(1,be*a),-be*yv(1,be*a)]],[V,rp])
        return C*jv(0,be*b)+D*yv(0,be*b)
    neighbor=[]
    for j in [-1,1]:
        qj=q*(M+j)/M; root=brentq(lambda x:profile(x,qj),1-1e-5,1+1e-5,xtol=1e-15)
        Q=mp.mpf(str(qj))*mp.mpf(str(hbar))*mp.mpf(str(c))/mp.mpf(str(e)); dE=mc2+K-mp.sqrt(mc2**2+(P-Q)**2)
        det=float(dE-mp.mpf(str(root)))*w
        neighbor.append(dict(index_offset=j,frequency_ratio=root,detuning_rad_per_s=det,main_g_over_abs_detuning=g/abs(det)))
    gap=(mp.sqrt((mc2+K)**2+2*mp.mpf(str(e))*mp.mpf(str(hbar))*B*mp.mpf(str(c))**2/mp.mpf(str(e))**2)-(mc2+K))*w
    return dict(B_T=B,sigma_m=sigma,gaussian_bore_tail=np.exp(-a*a/(2*sigma*sigma)),truncated_I0_overlap=overlap,L_m=L,M=M,g_rad_per_s=g,g_over_recoil=g/row['detuning_rad_per_s'],g_over_first_landau_gap=g/float(gap),Q_for_kappaT_point01=w*L/v/.01,neighbor=neighbor)

def density(M,t,b=.25,kappa=.12,gamma_phi=.07):
    # quantum Rabi test, cavity damping plus electronic dephasing; vec column-major
    d=2*(M+1); a=diags(np.sqrt(np.arange(1,M+1)),1,shape=(M+1,M+1),format='csr'); N=diags(np.arange(M+1,dtype=float),format='csr'); I=eye(d,format='csr',dtype=complex); sigx=csr_matrix([[0,1],[1,0]]); sigz=csr_matrix([[1,0],[0,-1]])
    H=kron(eye(2),N)+.5*kron(sigz,eye(M+1))+b*kron(sigx,a+a.T)
    L=-1j*(kron(I,H)-kron(H.T,I))
    for J in [np.sqrt(kappa)*kron(eye(2),a),np.sqrt(gamma_phi/2)*kron(sigz,eye(M+1))]:
        D=J.conj().T@J; L+=kron(J.conj(),J)-.5*(kron(I,D)+kron(D.T,I))
    rho=np.zeros((d,d),complex); rho[0,0]=1
    out=expm_multiply(L.tocsr()*t,rho.ravel(order='F')).reshape((d,d),order='F')
    assert abs(np.trace(out)-1)<1e-10 and np.linalg.eigvalsh(out).min()>-1e-10
    return out

def channel_checks():
    rows=[]; b=.25
    for t in [.4,1.2,2.0]:
        Mbig=14; target=density(Mbig,t,b)
        for M in [1,2,4,8]:
            small=density(M,t,b); ind=np.r_[np.arange(M+1),Mbig+1+np.arange(M+1)]; diff=target.copy(); diff[np.ix_(ind,ind)]-=small
            err=float(np.sum(np.abs(np.linalg.eigvalsh(diff))))
            bound=2*b*t*np.exp(3*b*t)/np.sqrt(M+1)
            assert err<=bound+1e-10
            rows.append(dict(t=t,M=M,M_reference=Mbig,trace_distance_norm=err,theorem_upper=bound))
    return rows

def self_fields(beta):
    # ratio U(v)/U(0) and c Pz(v)/U(0) for lab-rigid Gaussian
    den=lambda x:1-beta*beta*x*x
    U=quad(lambda x:((1-2*beta*beta*x*x+beta**4*x*x)+beta*beta*(1-x*x))/den(x)**2,0,1,epsabs=1e-13)[0]
    P=quad(lambda x:2*beta*(1-x*x)/den(x)**2,0,1,epsabs=1e-13)[0]
    # independent closed integrals for beta<1: U= (1-beta^2) I0+2 beta^2 I2? direct simplify
    # U integrand = (1+b^2) - (3b^2-b^4)x^2 divided by den^2.
    I0=.5*(1/(1-beta**2)+np.arctanh(beta)/beta)
    I2=(1/(1-beta**2)-np.arctanh(beta)/beta)/(2*beta**2)
    Uf=(1+beta**2)*I0-(3*beta**2-beta**4)*I2
    Pf=2*beta*(I0-I2)
    assert abs(U-Uf)<1e-10 and abs(P-Pf)<1e-10
    return dict(beta=beta,U_over_static=U,cP_over_static=P,small_v_energy_coefficient=(U-1)/beta**2,small_v_momentum_coefficient=P/beta)

def feld(T,kappa,kappae,F,budget,a0=0):
    # dimensionless action a^2; energy in units of hbar omega; control f in amplitude/time
    A=2*F/kappa; a=lambda t:A+(a0-A)*np.exp(-kappa*t/2)
    integ_a=lambda t:A*t+(a0-A)*(-np.expm1(-kappa*t/2))*2/kappa
    J=lambda t:2*F*integ_a(t)
    ts=T if J(T)<=budget else brentq(lambda t:J(t)-budget,0,T)
    aa=lambda t:a(t) if t<=ts else a(ts)*np.exp(-kappa*(t-ts)/2)
    out=kappae*quad(lambda t:aa(t)**2,0,T,points=[ts] if 0<ts<T else None,epsabs=1e-12)[0]
    used=J(ts); resid=a0*a0+used-aa(T)**2-kappa/kappae*out
    assert abs(resid)<1e-10
    # independent ODE run, constant smaller feed at fractions then stopping by budget
    comps=[]
    for frac in [.25,.5,.75,1.]:
        def rhs(t,y):
            a_,k_,out_=y; f=F*frac if k_>0 else 0.
            return [f-kappa*a_/2,-2*a_*f,kappae*a_*a_]
        def stop(t,y):return y[1]
        stop.terminal=True; stop.direction=-1
        sol=solve_ivp(rhs,[0,T],[a0,budget,0],events=stop,rtol=1e-10,atol=1e-12,max_step=.03)
        x,k_,o=sol.y[:,-1]; t=sol.t[-1]
        if t<T:o+=kappae*x*x*(-np.expm1(-kappa*(T-t)))/kappa
        assert o<=out+1e-7
        comps.append(float(o))
    return dict(T=T,kappa=kappa,kappa_external=kappae,F=F,budget=budget,switch_time=ts,energy_used=used,output=out,output_fraction=out/budget,energy_residual=resid,constant_fraction_feed_outputs=comps)

def metro(a,V,D):
    r=a*V; assert 0<r<1
    def score(m):
        A=a**m; vis=V**m; s=min(1/(1+A),D/(1-A*A),1.) if A<1 else .5
        F=4*m*m*vis*vis*A*A*s*(1-s)/(1-s+A*A*s)
        return F,s
    best=(-1.,0,0.); m=0
    while True:
        m+=1; f,s=score(m)
        if f>best[0]:best=(f,m,s)
        # bound F <= m^2 r^(2m) * 4 (loose): actually F <= 4 m^2 r^(2m)/(1+A)^2
        # unrestricted weight exact maximum from V3 guarantees this bound.
        if m>=-1/np.log(r) and 4*(m+1)**2*r**(2*(m+1))<best[0]:break
        assert m<100000
    return dict(amplitude=a,visibility=V,loss_cap=D,best_QFI=best[0],optimal_passes=best[1],optimal_sample_weight=best[2],last_evaluated=m,single_pass_QFI=score(1)[0])

def exact_metro(D):
    # Integer arithmetic proves the unique maximum of the specified multi-pass model.
    u=Q(19,20); v=Q(99,100)**2; r=u*v; scale=10**30
    def sqrt_bounds(q):
        l=isqrt(q.numerator*scale**2//q.denominator)
        lo=Q(l,scale); hi=Q(l+1,scale)
        assert lo*lo<=q<hi*hi
        return lo,hi
    def bounds(m):
        A2=u**m; vis2=v**m
        if A2 >= (1-D)**2:
            lo,hi=sqrt_bounds(A2); C=4*m*m*vis2*A2
            return C/(1+hi)**2,C/(1+lo)**2
        s=D/(1-A2); f=4*m*m*vis2*A2*s*(1-s)/(1-s+A2*s)
        return f,f
    rows=[]; m=0
    while True:
        m+=1; rows.append(bounds(m)); w=max(range(m),key=lambda i:rows[i][0]); lower,upper=rows[w]
        tail=4*(m+1)**2*r**(m+1)
        if r*Q(m+2,m+1)**2<=1 and tail<lower and all(hi<lower for i,(lo,hi) in enumerate(rows) if i!=w):break
        assert m<1000
    return dict(loss_cap=str(D),optimal_passes=w+1,last_evaluated=m,QFI_interval=[str(lower),str(upper)],QFI_approx=float(lower),tail_upper=float(tail),all_other_upper_max=float(max(hi for i,(lo,hi) in enumerate(rows) if i!=w)))

if __name__=='__main__':
    data=dict(scope='Local analytic-model floating-point diagnostics only. No material, full QED, or specialist solver certification.',environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__,platform=platform.platform()),geometry=[geometry(K) for K in [50000,100000,200000,300000]],channel=channel_checks(),self_fields=[self_fields(x) for x in [.001,.01,.1,.5,.8]],fel=[feld(5,1,.8,1,K) for K in [1,4,12,30]],metrology=[metro(np.sqrt(.95),.99,D) for D in [.01,.1,.5,1.]])
    data['guided_screen']=guided_screen(data['geometry'][0])
    data['exact_metrology']=[exact_metro(D) for D in [Q(1,100),Q(1,10),Q(1,2),Q(1)]]
    assert all(a['optimal_passes']==b['optimal_passes'] for a,b in zip(data['metrology'],data['exact_metrology']))
    (BASE/'verification_v7.json').write_text(json.dumps(data,indent=2)+'\n'); print(json.dumps(data,indent=2))
