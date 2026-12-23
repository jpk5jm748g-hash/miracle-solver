#!/usr/bin/env python3
"""V3 all-Fourier-mode *interval* Routh certificate for engineered polariton ring.
No floating-point eigenvalue list is used for the proof certificate.
For j >=14: rational Gershgorin estimate. For 1..13: 70-digit
outward-directed Decimal intervals enclosing pi via a rational Machin identity.
"""
from fractions import Fraction as F
from decimal import Decimal as Z, Context, ROUND_FLOOR, ROUND_CEILING
from math import comb
from pathlib import Path
import json

root=Path(__file__).resolve().parent
prec=75
loctx=Context(prec=prec,rounding=ROUND_FLOOR)
hictx=Context(prec=prec,rounding=ROUND_CEILING)

class IV:
    def __init__(self, a, b=None):
        self.l=Z(str(a)) if not isinstance(a,Z) else a
        self.h=self.l if b is None else (Z(str(b)) if not isinstance(b,Z) else b)
        assert self.l<=self.h
    @staticmethod
    def cv(x): return x if isinstance(x,IV) else IV(x)
    def __add__(self,x):
        x=self.cv(x)
        return IV(loctx.add(self.l,x.l),hictx.add(self.h,x.h))
    __radd__=__add__
    def __neg__(self): return IV(-self.h,-self.l)
    def __sub__(self,x): return self+(-self.cv(x))
    def __rsub__(self,x): return self.cv(x)-self
    def __mul__(self,x):
        x=self.cv(x)
        aa=[loctx.multiply(a,b) for a in (self.l,self.h) for b in (x.l,x.h)]
        bb=[hictx.multiply(a,b) for a in (self.l,self.h) for b in (x.l,x.h)]
        return IV(min(aa),max(bb))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=self.cv(x)
        assert x.l>0 or x.h<0, ('Interval denominator contains zero',x)
        rec=IV(loctx.divide(Z(1),x.h),hictx.divide(Z(1),x.l))
        return self*rec
    def __rtruediv__(self,x): return self.cv(x)/self
    def __pow__(self,n):
        assert n>=0 and isinstance(n,int)
        if n==0:return IV(1)
        if n==1:return self
        if n%2==0 and self.l<0<self.h:
            return IV(0,max(hictx.multiply(self.l,self.l),hictx.multiply(self.h,self.h)))
        v=IV(1)
        for _ in range(n):v=v*self
        return v
    def __repr__(self):return f'[{self.l},{self.h}]'

# Machin pi bounds via alternating Taylor series with rational terms.
def arctan_partial(den,n):return sum(((-1)**k)*F(1,den**(2*k+1)*(2*k+1)) for k in range(n))
pilo=16*arctan_partial(5,16)-4*arctan_partial(239,7)
pihi=16*arctan_partial(5,17)-4*arctan_partial(239,6)
# The identity pi/4=4 atan(1/5)-atan(1/239) is exact;
# alternating truncation gives rigorous containment.
assert pilo>F(3141592653589793,10**15)
assert pihi<F(3141592653589794,10**15)
pi=IV('3.141592653589793','3.141592653589794')

# Exact rational sample: D=1/2,g=1,g_R=9/20,gamma=R=gamma_R=1,
# P=12/5, rho=7/5, Gamma=12/5, L=16, kappa=1/10, eta=2/5.
D=IV('0.5'); g=IV(1); gr=IV('0.45');gam=IV(1); R=IV(1)
rho=IV('1.4');Gamma=IV('2.4');kappa=IV('0.1')
q=15*pi/16
omega=IV('0.04')

def conv(a,b):
    out=[IV(0) for _ in range(len(a)+len(b)-1)]
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]=out[i+j]+x*y
    return out

def routh_first_cols_desc(coeff):
    # Degree-six real polynomial descending order; build full Routh array.
    assert len(coeff)==7
    rows=[[coeff[j] for j in (0,2,4,6)], [coeff[j] if j<7 else IV(0) for j in (1,3,5,7)]]
    assert rows[0][0].l>0 and rows[1][0].l>0
    for _ in range(2,7):
        a,b=rows[-2:]
        row=[]
        for col in range(3):
            ap=a[col+1] if col+1<len(a) else IV(0)
            bp=b[col+1] if col+1<len(b) else IV(0)
            row.append((b[0]*ap-a[0]*bp)/b[0])
        assert row[0].l>0, f'failed Routh row {len(rows)}: {row[0]}'
        rows.append(row)
    return [r[0] for r in rows]

records=[]
for j in range(1,14):
    k=pi*j/8
    delta=kappa*k*k
    c=2*D*q*k
    A=R*gam*rho
    B=D*k*k*(D*k*k+2*g*rho)
    C=2*D*gr*gam*rho*k*k
    r2=Gamma+2*delta
    r1=delta*delta-c*c+B+2*Gamma*delta+A
    r0=Gamma*(delta*delta-c*c+B)+A*delta-C
    s2=2*c
    s1=2*c*(delta+Gamma)
    s0=c*(2*Gamma*delta+A)
    # The real six-degree polynomial is p_{k,c} * p_{k,-c} = P^2+Q^2.
    real_poly=conv([r0,r1,r2,IV(1)],[r0,r1,r2,IV(1)])
    imag_poly=conv([s0,s1,s2,IV(0)],[s0,s1,s2,IV(0)])
    real_poly=[a+b for a,b in zip(real_poly,imag_poly)]
    # Re(lambda)<-omega iff F(z-omega) is Hurwitz.
    shifted=[sum((real_poly[i]*comb(i,m)*((-omega)**(i-m)) for i in range(m,7)),IV(0)) for m in range(7)]
    cols=routh_first_cols_desc(list(reversed(shifted)))
    lower=[str(v.l) for v in cols]
    assert all(v.l>0 for v in cols)
    records.append({'j':j,'routh_first_col_lower_bounds':[str(v.l.quantize(Z('0.000001'),rounding=ROUND_FLOOR)) for v in cols],
                    'min_nontrivial_lower_bound':str(min(v.l for v in cols[1:]).quantize(Z('0.000001'),rounding=ROUND_FLOOR))})
# Exact rational Gershgorin high-frequency certificate (no pi evaluation).
# sqrt(g_R^2+(R/2)^2)=sqrt(181)/20 < 673/1000.
assert F(181,400)<F(673,1000)**2
r_bound=F(7,5)+4*F(7,5)*F(673,1000)/F(12,5)
# delta >= kappa*(14*pi/8)^2 and pi>157/50=3.14.
delta_lower=F(1,10)*F(7,4)**2*F(157,50)**2
high_gap=delta_lower-r_bound
assert high_gap>F(4,100)
assert F(12,5)/2 >F(4,100)
assert F(2,5)/2>F(4,100)
# homogeneous density-reservoir k0: eigenvalues (-Gamma +/- sqrt(Gamma^2-4A))/2 = -1,-1.4
# goldstone one-dimensional zero; transverse real <=-eta/2.
assert F(12,5)**2 - 4*F(7,5) ==F(4,25)

out={
 'method':'outward-directed Decimal interval evaluation + rational Machin pi enclosure + Gershgorin',
 'pi_coarse_interval':['3.141592653589793','3.141592653589794'],
 'pi_inclusion_proved_by_rational_Machin':True,
 'model':{'D':'1/2','g':'1','g_R':'9/20','R':'1','gamma':'1','gamma_R':'1','P':'12/5','rho0':'7/5','Gamma':'12/5','L':'16','eta':'2/5','kappa':'1/10','qstar':'15*pi/16','winding':'7.5'},
 'shift_omega':'1/25',
 'low_mode_interval_routh':records,
 'low_modes_strictly_left_of_minus_1_over_25':True,
 'high_mode_start_index':14,
 'gershgorin_field_row_radius_upper':str(r_bound),
 'high_mode_diffusive_decay_lower':str(delta_lower),
 'high_mode_real_part_negative_gap_lower':str(high_gap),
 'high_mode_bound_exceeds_1_over_25':True,
 'transverse_decay_at_least':'1/5',
 'homogeneous_nonzero_eigenvalues':['-1','-7/5'],
 'overall_nonGoldstone_spectral_gap_at_least':'1/25'
}
(root/'results'/'continuum_interval_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print('Certified low modes j=1..13, Re lambda<-1/25')
for row in records:print(row['j'],row['min_nontrivial_lower_bound'])
print('Certified high modes j>=14, Gershgorin margin:',str(high_gap),' > 1/25')
print('All nonGoldstone spectral modes satisfy Re lambda <-1/25 (strict).')
