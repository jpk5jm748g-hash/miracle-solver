"""Exact rational phase ranking for an analytic finite volume benchmark."""
from fractions import Fraction as Q
from pathlib import Path
import json

V=[Q(8)+Q(i,20) for i in range(121)]
h=Q(1,20)

def EA(v): return (v-12)**2/10

def EB(v): return (v-10)**2/8+Q(1,4)

def box(fun,M,p):
    u=min(fun(v)+p*v for v in V)
    return u-M*h*h/8,u

def main():
    rows=[]
    for p in [Q(1,8),Q(1,7)]:
        a=box(EA,Q(1,5),p);b=box(EB,Q(1,4),p)
        d=(b[0]-a[1],b[1]-a[0]);exact=Q(1,4)-2*p+p*p/2
        assert d[0]<=exact<=d[1]
        rows.append(dict(P=str(p),A=list(map(str,a)),B=list(map(str,b)),B_minus_A=list(map(str,d)),exact=str(exact),B_minus_A_float=list(map(float,d))))
    assert Q(rows[0]['B_minus_A'][0])>0 and Q(rows[1]['B_minus_A'][1])<0
    out=dict(model='analytic dimensionless two quadratic branches, V in [8,14]',spacing=str(h),rows=rows,unique_crossing_bracket=['1/8','1/7'])
    Path(__file__).with_name('enthalpy_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
