"""Floating-point independent radial ODE cross-check of a rigorous analytic
scattering-length bound; NOT an interval-certified numerical value."""
from math import pi,exp,sqrt
from scipy.integrate import solve_ivp

def check(g,m=1,M=1,sigma=1,R=13):
    mu=m*M/(m+M)
    def rhs(r,y):
        w=exp(-0.5*(r/sigma)**2)/((2*pi*sigma*sigma)**1.5)
        return [y[1],2*mu*g*w*y[0]]
    x=solve_ivp(rhs,(0,R),[0,1],rtol=1e-12,atol=1e-13,method='DOP853')
    u,up=x.y[:,-1]
    a=R-u/up
    alpha=mu*g/(2*pi)
    lo=alpha/(1+alpha*sqrt(2/pi)/sigma)
    hi=alpha
    return {'g':g,'a_ode_approx':a,'a_lower_analytic':lo,'a_upper_analytic':hi,'inside':lo<a<hi}

if __name__=='__main__':
    for g in (1,2,4,16,128):
        r=check(g)
        assert r['inside']
        print(r)
