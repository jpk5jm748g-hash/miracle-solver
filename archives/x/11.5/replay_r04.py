"""Independent verification of archived witnesses. No optimizer or external service."""
import json, math
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
from verify_r04 import primal,dual,psd,radial_iv,ext_iv,c_iv,ir,classical
r=json.loads(Path('r04_results.json').read_text()); w=r['mode_dependent_control']; iv.dps=80
pv=list(map(F,w['primal']));dv=list(map(F,w['dual']))
u,pm,K=primal(pv);l,dm=dual(dv)
assert len(pv)==14 and len(dv)==12 and all(psd(m) for m in pm+dm)
assert l==F(w['lower']) and u==F(w['upper']) and u-l==F(w['gap'])
assert F('0.04743133917')<l<=u<F('0.04743295111') and u-l<F('0.000001612')
print('PASS exact rational primal-dual gap < 1.612e-6; no optimizer')
s=r['sphere'];x=iv.mpf(1)/5;eps=iv.mpc(*s['epsilon_true']);a=x*x*eps
p,pp,z,zp=ext_iv(x);m=radial_iv(a,32);b=(m*p-x*pp)/(x*zp-m*z)
bm=c_iv(complex(*s['b_measured']));em=c_iv(complex(*s['epsilon_recovered'])); mi=x*(pp+bm*zp)/(p+bm*z)
assert abs(b-bm).b<iv.mpf('8e-13');assert abs(x*x*em).b<1
h=F(53,447);delta=2*h+h*h;beta=x/(x*abs(zp)+iv.mpf(9)/4*abs(z))
res=abs(radial_iv(x*x*em,32)-mi);cert=5*(res+abs(mi-m))/((1-ir(delta))*x*x)
# A posteriori radius using known noise bound only, not the true epsilon.
robust=5*(res+x*iv.mpf('8e-13')/(abs(p+bm*z)*beta))/((1-ir(delta))*x*x)
assert cert.b<iv.mpf('8.029e-8') and robust.b<iv.mpf('1.8e-7')
assert abs(em-eps).b<=cert.b
print('PASS full-wave sphere inverse: synthetic certificate',cert.b,'blind noise radius',robust.b)
classical()
# Certified erfcx via alternating erf series with tail enclosure, 300-digit intervals.
# max z^2=200; after 1000 the term magnitudes decrease, hence next-term remainder.
iv.dps=300
for row in r['damage']:
    sig=iv.mpf(str(row['sigma_Gamma'])); a=iv.mpf('0.5'); z=iv.sqrt(2)*a*sig
    term=z; total=z
    for n in range(1,1001):
        term*= -z*z/n;total+=term/(2*n+1)
    nxt=abs(term*z*z/(1001*2003)); total+=iv.mpf([-1,1])*nxt
    ex=iv.exp(z*z)*(1-2*total/iv.sqrt(iv.pi))
    J=iv.mpf('.4')*iv.sqrt(2*iv.pi)*sig/a*ex
    A=iv.mpf('.4')*J;D=iv.mpf('.1')*J;S=iv.mpf('.2')*J;T=1-A-S
    for name,val in [('absorption',A),('damage',D),('scattering',S),('transmission',T)]:
        assert val.a>=0 and abs(val-iv.mpf(str(row[name]))).b<iv.mpf('1e-12')
    print('PASS Gaussian branching at sigma=',row['sigma_Gamma'],'absolute table discrepancy < 1e-12')
# Exact information ledger and interval optimum for fixed iid probe family.
iv.dps=80;eta=F(3,5);p=F(1,2);s=1-p+p*eta;B=p/(s*(1-eta));C=p*(1-p)/(eta*s);D=4*p*eta*(1-p)/s
assert [str(B),str(C),str(D)]==[r['fisher'][k] for k in ['B','C','D']]
a=1/(eta*(1-eta)**2);d=4*eta/(1-eta);v=iv.sqrt(1/ir(d))/(iv.sqrt(1/ir(a))+iv.sqrt(1/ir(d)))
ps=(1-v)/(1-v+ir(eta)*v);cost=(iv.sqrt(1/ir(a))+iv.sqrt(1/ir(d)))**2
assert abs(ps-iv.mpf(str(r['fisher']['dose_optimal_p_equal_weights']))).b<iv.mpf('1e-14')
assert abs(cost-iv.mpf(str(r['fisher']['optimal_dose_times_sum_variance']))).b<iv.mpf('1e-14')
print('PASS exact information tradeoff and equal-weight optimum')
print('ALL R04 CERTIFICATES PASS')
