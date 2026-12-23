#!/usr/bin/env python3
"""Independent floating-point regression for the exact-rational R5 enclosure.
None of these floating-point checks is used to decide the mathematical signs.
"""
from pathlib import Path
import json, math, numpy as np
from scipy import constants as c
from scipy.integrate import quad
from r5_exact_certificate import input_model, W0,W1,W2

def kernel(r,kappa):
    norm=np.linalg.norm(r);h=r/norm;x=kappa*norm
    a=1+x+x*x;b=3+3*x+x*x
    return math.exp(-x)/norm**3*(b*np.outer(h,h)-a*np.eye(3))

def check_q():
    worst=[0.,0.]
    for vparam in np.linspace(-1,1,601):
        v=np.array([vparam, math.sqrt(max(0,1-vparam*vparam)),0.]);h=np.array([1.,0,0]);I=np.eye(3);z=vparam*vparam
        q1=np.outer(v,h)+np.outer(h,v)-3*vparam*np.outer(h,h)+vparam*I
        q2=2*np.outer(v,v)-6*vparam*(np.outer(v,h)+np.outer(h,v))+(15*z-3)*np.outer(h,h)+(1-3*z)*I
        one=float(np.linalg.norm(q1,2));two=float(np.linalg.norm(q2,2))
        assert one<1.5+1e-12 and two<3+1e-12
        worst[0]=max(worst[0],one);worst[1]=max(worst[1],two)
    return worst

def check_derivative():
    rng=np.random.default_rng(42189);ratio=[0.,0.,0.]
    for _ in range(200):
        rmag=float(rng.uniform(.7,6.));kap=float(rng.uniform(0,2.));u=rng.standard_normal(3);u/=np.linalg.norm(u)
        v=rng.standard_normal(3);v/=np.linalg.norm(v)
        hstep=1e-4*rmag
        rr=rmag*u; K0=kernel(rr,kap)
        K1=(kernel(rr+hstep*v,kap)-kernel(rr-hstep*v,kap))/(2*hstep)
        K2=(kernel(rr+hstep*v,kap)-2*K0+kernel(rr-hstep*v,kap))/hstep**2
        x=kap*rmag; e=math.exp(-x)
        bound=[e*float(W0(x))/rmag**3,e*float(W1(x))/rmag**4,e*float(W2(x))/rmag**5]
        nrm=[np.linalg.norm(K0,2),np.linalg.norm(K1,2),np.linalg.norm(K2,2)]
        for j in range(3):
            ratio[j]=max(ratio[j],nrm[j]/bound[j]);assert nrm[j]<bound[j]*1.001
    return ratio

def actual_centerline(d,n):
    R=.5;kap=n*2*math.pi*c.k*300/(c.hbar*c.c)*1e-6
    xi=n*2*math.pi*c.k*300/c.hbar
    f=lambda om,ga:om**2/(om**2+ga*xi+xi**2)
    fa=f(1.5e15,.12e15);fb=f(1.8e15,.14e15)
    def F(s):
        cs=math.cos(s);r2=d*d+R*R-2*d*R*cs; r=math.sqrt(r2)
        x=kap*r;A=1+x+x*x;B=3+3*x+x*x
        return math.sin(s)**2 * math.exp(-2*x)*A*(A+B*R*(d*cs-R)/r2)/(2*r**6)
    integral,eps=quad(F,0,2*math.pi,epsabs=1e-15,epsrel=1e-13)
    return 8*d**6*fa*fb*integral/(2*math.pi),eps

def actual_shape_error_integral(d,n):
    R=.5;mu=.03**2/(4*.5);nu=(.03**2+.015**2)/4+3*.06**2/5;ell=.09
    kap=n*2*math.pi*c.k*300/(c.hbar*c.c)*1e-6
    def G(s):
        r=math.sqrt(d*d+R*R-2*d*R*math.cos(s))
        x=kap*r;y=kap*(r-ell)
        t1=2*mu*float(W0(x))*float(W1(x))*math.exp(-2*x)/r**7
        t2=nu*(float(W1(y))**2+float(W0(y))*float(W2(y)))*math.exp(-2*y)/(r-ell)**8
        return t1+t2
    val,err=quad(G,0,math.pi,epsabs=1e-14,epsrel=1e-12)
    return 8*d**6*val/math.pi,err

def main():
    root=Path(__file__).resolve().parent.parent
    data=json.load(open(root/'results/r5_exact_certificate.json'))
    ratios=check_derivative(); q_bounds=check_q()
    rows=[]
    for rec in data['certificates']:
        d=float(eval(rec['d_um']))
        for n in (1,2):
            actual,err=actual_centerline(d,n)
            shape,sherr=actual_shape_error_integral(d,n)
            low=rec['display'][f'mode{n}_center_lower']
            upper=rec['display'][f'mode{n}_shape_upper']
            assert actual>low and shape<upper
            rows.append({'d_um':d,'mode_n':n,'centerline_integrated':actual,'Jensen_lower_exact':low,'shape_majorant_integral':shape,'shape_Darboux_upper_exact':upper,'quad_error_estimate':err+sherr})
    result={'name':'R5 independent checks; not mathematical sign evidence',
            'Q_prime_max_observed':q_bounds[0],'Q_doubleprime_max_observed':q_bounds[1],
            'Yukawa_norm_to_W_bounds_largest_ratios':ratios,'results':rows,'status':'PASS'}
    (root/'results/r5_independent_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print('R5 INDEPENDENT CHECKS PASS')
    print('Q norms observed maxima',q_bounds)
    print('Yukawa directional derivative ratios',ratios)
    for x in rows:
        print(f"d={x['d_um']:.2f} n={x['mode_n']}: centreline={x['centerline_integrated']:.9f} > Jensen={x['Jensen_lower_exact']:.9f}; shape={x['shape_majorant_integral']:.9f} < rational Darboux={x['shape_Darboux_upper_exact']:.9f}")
if __name__=='__main__':main()
