import mpmath as m, itertools, json
m.mp.dps=45
a=1/m.mpf('137.035999084'); z=55*a
GF=m.mpf('1.1663787e-5')*m.mpf('0.1973269804')**3/(m.mpf('2.7211386246e-8')*m.mpf('52917.7210903')**3)
lc=m.mpf('386.15926764')
def state(n,k):
    g=m.sqrt(k*k-z*z); nr=n-abs(k)
    e=1/m.sqrt(1+(z/(nr+g))**2); l=m.sqrt(1-e*e)
    p=[m.mpf(1)]; q=[(g+k)/z]
    for j in range(1,nr+1):
        v=m.lu_solve(m.matrix([[g+j+k,-z],[z,g+j-k]]),m.matrix([l*p[-1]+(1+e)*q[-1],l*q[-1]+(1-e)*p[-1]]))
        p.append(v[0]); q.append(v[1])
    assert max(abs(l*p[-1]+(1+e)*q[-1]),abs(l*q[-1]+(1-e)*p[-1]))<m.mpf('1e-38')
    norm=m.sqrt(sum((p[i]*p[j]+q[i]*q[j])*m.gamma(2*g+i+j+1)/(2*l)**(2*g+i+j+1) for i in range(nr+1) for j in range(nr+1)))
    return e,g,l,[v/norm for v in p],[v/norm for v in q]
s=state(1,-1); p=state(2,1)
def radial(st,x):
    e,g,l,P,Q=st; f=x**g*m.exp(-l*x)
    return f*m.polyval(P[::-1],x),f*m.polyval(Q[::-1],x)
def overlap(R):
    sig=R/(lc*m.sqrt(3))
    def fun(t):
        P,Q=radial(s,sig*t); U,V=radial(p,sig*t)
        return (U*Q-V*P)*m.exp(-t*t/2)/((2*m.pi)**m.mpf('1.5')*sig**2*a**3)
    return m.quad(fun,[0,1,3,8,16,m.inf])
def charge_shift(st,R):
    sig=R/(lc*m.sqrt(3))
    def fun(t):
        P,Q=radial(st,sig*t)
        return (P*P+Q*Q)*z*m.erfc(t/m.sqrt(2))/t/a**2
    return m.quad(fun,[0,1,3,8,16,m.inf])
def f(x): return float(x)
q=-m.mpf('73.23')
radii=[m.mpf('4.6'),m.mpf('4.8'),m.mpf('5.0')]
out={'GF_au':f(GF),'binding_Eh':[f((t[0]-1)/a**2) for t in [s,p]],'gaussian_overlap_a0^-3':[f(overlap(r)) for r in radii],'weak_imag_Eh':[f(GF*q*overlap(r)/(2*m.sqrt(2))) for r in radii],'finite_charge_first_order_Eh':[f(charge_shift(t,radii[1])) for t in [s,p]]}
out['E1_radial_a0']=f(m.quad(lambda x: x*(radial(s,x)[0]*radial(p,x)[0]+radial(s,x)[1]*radial(p,x)[1])*a,[0,1,5,20,80,m.inf]))
v=m.mpf('1.5924')/m.mpf('5.14220674763e12')*m.mpf('27.064')*78/m.mpf('0.8977e-11')
out['PDG_QW']=-f(v); out['PDG_sigma_exp']=f(v*m.sqrt((m.mpf('0.0055')/m.mpf('1.5924'))**2+(m.sqrt(m.mpf('0.025')**2+m.mpf('0.021')**2)/m.mpf('27.064'))**2)); out['PDG_sigma_K']=f(v*m.mpf('0.0040')/m.mpf('0.8977'))
out['counts_0p1pct_E100Vcm']=f((100/(2*m.mpf('0.0015924')*m.mpf('0.001')))**2)
out['walsh_orthogonal']=all(sum(m.fprod(x[i] for i in range(3) if ((j^k)>>i)&1) for x in itertools.product([-1,1],repeat=3))==(8 if j==k else 0) for j in range(8) for k in range(8))
assert 72 < abs(out['PDG_QW']) < 74
out['weak_radius_log_slope_4p6_5p0']=f(m.log(abs(overlap(radii[2])/overlap(radii[0])))/m.log(radii[2]/radii[0]))
out['point_nuclear_leading_log_slope']=f(2*s[1]-2)
# Exact finite-dimensional linear-response regression with parity (even, odd, even).
H=m.matrix([[0,0,0],[0,2,0],[0,0,5]])
W=m.matrix([[0,-1j,0],[1j,0,2j],[0,-2j,0]])
D=m.matrix([[0,3,0],[3,0,4],[0,4,0]])
# For |a>=|0>, |b>=|2>, <b|D R_a W + W R_b D|a>.
amp=D[2,1]*W[1,0]/(H[0,0]-H[1,1])+W[2,1]*D[1,0]/(H[2,2]-H[1,1])
out['three_level_weak_amplitude_imag']=f(m.im(amp))
assert abs(amp+4j)<m.mpf('1e-38')
print(json.dumps(out,indent=2))
