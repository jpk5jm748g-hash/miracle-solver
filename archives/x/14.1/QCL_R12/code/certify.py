"""Exact rational root isolation + interval upper and feasible lower bounds.
Constants are exact rationalizations of the stated R1 binary64-derived inputs.
No claim about continuum material/device models or exact transcendental constants.
"""
import json,itertools
import numpy as np
import sympy as sp
import qcl as r
from scipy.constants import e
s=sp.Symbol('s'); R=lambda x:sp.Rational(float(x)); P=lambda x:sp.Poly(x,s,domain=sp.QQ)
def mul(a,b):
    q=[x*y for x in a for y in b];return min(q),max(q)
def ev(p,I):
    out=(sp.S(0),sp.S(0))
    for a in p.all_coeffs():
      x,y=mul(out,I);out=(x+a,y+a)
    return out

def run():
    pp=r.params(r.bands(.025,3));gap,Q,sigma,a=pp;A,b,k,rr=map(R,r.rates(300,*[gap,Q,a]));upper=sp.S(0);lower=sp.S(0); count=0;feascount=0;winner=None;uppercase=None
    for N,ns,Om in itertools.product([20,30,40,50,60],[1,2,3,4,5],[.3,.6,1.,1.5,2.]):
      w=(R(r.PHI)+(rr+A+s)/2)/(2*R(Om)**2);U=A+s;B=b+s;wi=P(k+U*k*w+B);wu=P(B+rr*B*w+k);wl=P(rr*U*w+U+rr);Z=wi+wu+wl;dn=wu-wl;jn=k*wl-rr*wi
      Cg=R(.75*(1-np.exp(-N/18))*sigma*ns*1e15/(r.L*1e-9)/100);II=R(e*ns*1e15*1e12*r.AREA);jlim=R(e*ns*1e15*1e12/1e7);amn=Cg*dn-R(r.AI)*Z
      num=N*R(gap)*P(s)*amn*Z;den=Cg*jn*(R(N*r.FIELD*r.L+r.VC)*Z+R(r.RS)*II*jn);crit=num.diff()*den-num*den.diff();con=[amn-Z,20*Z-amn,5*Z-jlim*jn,dn,jn]
      # bounded positive-inversion feasible domain: Z grows quadratically, dn <= affine; am>=1 prevents infinity.
      assert Z.LC()>0 and con[0].LC()<0
      ivs=[(sp.S(0),sp.S(0))]
      for poly in [crit]+con:
        if poly.is_zero:continue
        ivs += [I for I,m in poly.intervals(eps=sp.Rational(1,10**15),inf=0)]
      for I in ivs:
        count+=1
        if any(ev(p,I)[1]<0 for p in con):continue
        d=ev(den,I);n=ev(num,I)
        if d[0]<=0:
          # zero-current candidate cannot occur here because jn positive for nonnegative s in this parameter set.
          raise RuntimeError(('nonpositive denominator enclosure',N,ns,Om,I,d))
        feascount+=1;up=max(n[0]/d[0],n[0]/d[1],n[1]/d[0],n[1]/d[1]);
        if up>upper:upper=up;uppercase=[N,ns,Om,float(I[0]),float(I[1])]
        # feasible rational candidates from interval midpoint or adjacent endpoints
        for x in [I[0],I[1],(I[0]+I[1])/2,I[0]-sp.Rational(1,10**12),I[1]+sp.Rational(1,10**12)]:
          if x>=0 and all(p.eval(x)>=0 for p in con) and den.eval(x)>0:
            val=num.eval(x)/den.eval(x)
            if val>lower:lower=val;winner=[N,ns,Om,float(x)]
    result={'scope':'125 discrete N,ns,Omega tuples, continuous mirror loss 1..20 cm^-1, 300 K, current density <=5 kA/cm^2, R1 exact rationalized reduced coefficients','root_intervals':count,'possibly_feasible_intervals':feascount,'lower_exact':str(lower),'upper_exact':str(upper),'lower_decimal':str(sp.N(lower,22)),'upper_decimal':str(sp.N(upper,22)),'width_decimal':str(sp.N(upper-lower,8)),'lower_design':winner,'upper_design_interval':uppercase}
    assert lower<=upper and upper-lower<sp.Rational(1,10**8)
    (r.D/'r2_certificate.json').write_text(json.dumps(result,indent=2));print(result,flush=True)
if __name__=='__main__':run()
