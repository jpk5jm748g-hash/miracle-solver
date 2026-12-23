# Analytic Taylor-remainder bound for the point-Coulomb Gaussian overlap.
# The formula is rigorous in exact arithmetic; mpmath evaluation is not interval arithmetic.
import contextlib, io, json
with contextlib.redirect_stdout(io.StringIO()):
    from dirac_point import m, a, lc, s, p, overlap

def moment(k): return 2**((k-1)/2)*m.gamma((k+1)/2)
def series(R,M):
    _,g,ls,Ps,Qs=s; _,_,lp,Pp,Qp=p
    sig=R/(lc*m.sqrt(3)); b=(ls+lp)*sig
    cs=[Pp[j]*Qs[0]-Qp[j]*Ps[0] for j in range(len(Pp))]
    pref=sig**(2*g-2)/((2*m.pi)**m.mpf('1.5')*a**3)
    val=pref*sum(c*sig**j*sum((-b)**k/m.factorial(k)*moment(2*g+j+k) for k in range(M+1)) for j,c in enumerate(cs))
    rem=pref*sum(abs(c)*sig**j*b**(M+1)/m.factorial(M+1)*moment(2*g+j+M+1) for j,c in enumerate(cs))
    return val,rem
out=[]
for R in map(m.mpf,['4.6','4.8','5.0']):
    value,bound=series(R,12); err=abs(value-overlap(R))
    assert err <= bound
    out.append(dict(R=float(R),series=m.nstr(value,30),analytic_remainder_bound=m.nstr(bound,8),quad_difference=m.nstr(err,8)))
print(json.dumps(out,indent=2))
