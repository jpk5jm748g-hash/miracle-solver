#!/usr/bin/env python3
"""R14 exact outward-rounded fixed-point Taylor certificate for the saved R14 reduced-field control.
All enclosures use Python integers and exact rational inputs. The initial
floating eigenvector is merely a candidate; exact residual + isolated roots
certify it. Local Cauchy remainder is accumulated with exact unitarity.
"""
import argparse,csv,json,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as sy
import verify_r5 as R5
B=100; SCALE=1<<B; K=34; SUB=10; H=F(1,120)
def iv(x):
    x=F(x);n=x.numerator*SCALE;d=x.denominator
    return n//d,-((-n)//d)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):
    p=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]);return min(p)//SCALE,-((-max(p))//SCALE)
def div(a,n):return a[0]//n,-((-a[1])//n)
def isum(xs):
    a=b=0
    for x,y in xs:a+=x;b+=y
    return a,b
Z=(0,0)
def sincos(x):
    xx=neg(mul(x,x));s=st=x;c=ct=iv(1)
    for j in range(1,31):
        st=div(mul(st,xx),(2*j)*(2*j+1));ct=div(mul(ct,xx),(2*j-1)*(2*j));s=add(s,st);c=add(c,ct)
    # |x|<=3.15. Taylor remainders for degree 61/60 < 1 ulp.
    assert F(63,20)**61/math.factorial(61)<F(1,SCALE)
    assert x[0]>=-iv(F(63,20))[1] and x[1]<=iv(F(63,20))[1]
    return (s[0]-1,s[1]+1),(c[0]-1,c[1]+1)
def mat(m):return [[(j,iv(F(str(m[i,j])))) for j in range(m.cols) if m[i,j]!=0] for i in range(m.rows)]
def mv(m,x):return [isum(mul(v,x[j]) for j,v in row) for row in m]
def conv(a,seq,k):return [isum(mul(a[j],seq[k-j][i]) for j in range(k+1)) for i in range(6)]
def sqrtup(x):
    assert x>=0
    return F(math.isqrt((x.numerator*SCALE*SCALE)//x.denominator)+1,SCALE)
def quad(G,x):return (x.conjugate().T*G*x)[0].expand()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=Path('results'));out=ap.parse_args().out
    with (out/'r14_control_candidate.csv').open() as f:nodes=[F(x['peierls_phase']) for x in csv.DictReader(f)]
    assert len(nodes)==241 and nodes[0]==nodes[-1]==0 and max(abs(x) for x in nodes)<F(314,100) and max(abs(a-b) for a,b in zip(nodes,nodes[1:]))<F(63,10)
    q=R5.build_integer_data();G=q['G'];hu,hc,bs=q['hu'],q['hc'],q['bs'];H0=hu+hc
    # Exact root isolation, plus exact operator bounds in the Gram metric.
    roots=q['Hu']+q['Hc'];ints=roots.charpoly().as_poly().intervals(eps=sy.Rational(1,10**16));assert ints[0][1]==1 and ints[1][0][0]>sy.Rational(-1) and ints[0][0][1]<sy.Rational(-13,10)
    assert q['dim']==6 and all(G[j,j]<=1 for j in range(6))
    # Exact Hermitian eigenvalue bounds: check characteristic roots for both hopping quadratures.
    for M in [hc,sy.I*bs]:
        cp=M.charpoly();poly=sy.Poly(cp.as_expr(),cp.gen,domain=sy.QQ);rr=poly.intervals();assert rr[0][0][0]>=-4 and rr[-1][0][1]<=4
    assert hu.charpoly().as_poly().intervals()[-1][0][1]<=16 and hu.charpoly().as_poly().intervals()[0][0][0]>=0
    # Cauchy disk |w|=3/120 about each real step origin. For linear segments: the following larger cubic-smoothstep bound is conservative:
    # |Im A| <= max |delta| * 0.3 < 1.89; exp(1.89)<7.
    # ||H|| <=16+8*7=72; exp(72*3/120)<230. Establish exponential inequalities
    # with positive rational series and geometric tail, not floating comparisons.
    def exp_upper(x):
        t=s=F(1)
        for j in range(1,80):t=t*x/j;s+=t
        return s+(t*x/80)/(1-x/81)
    assert max(abs(a-b) for a,b in zip(nodes,nodes[1:]))*F(3,10)<F(189,100)
    assert exp_upper(F(189,100))<7 and exp_upper(F(27,5))<230
    # Initial rational candidate in B coordinates, validated by exact residual.
    bf=np.array(q['B'],float);_,v=np.linalg.eigh(np.array(roots,float));x=np.linalg.lstsq(bf,v[:,0],rcond=None)[0]
    rr=[iv(F(float(a))) for a in x];p=[((a+b)//2,(a+b)//2) for a,b in rr];z=[Z]*6
    def exact(x,y):return sy.Matrix([sy.Rational(a[0],SCALE)+sy.I*sy.Rational(b[0],SCALE) for a,b in zip(x,y)])
    p0=exact(p,z);lam=sy.Rational(-1320234958272,10**12);assert ints[1][0][0]-lam>sy.Rational(3,10)
    normsq=F(str(quad(G,p0)));res=H0*p0-lam*p0;resbound=sqrtup(F(str(quad(G,res))))
    err=abs(normsq-1)+F(20,3)*resbound
    initial_err=err;assert err<F(1,10**8)
    A,Bm,C=map(mat,(hu,hc,bs));tail=F(690,3**(K+1));roundsum=F(0)
    for seg in range(240):
        delta=nodes[seg+1]-nodes[seg]
        for sub in range(SUB):
            u=F(sub,SUB);a0=nodes[seg]+delta*u
            a=[iv(delta/SUB),Z,Z]
            sn,cs=sincos(iv(a0));s=[sn];c=[cs]
            for k in range(K-1):
                s.append(div(isum(mul(mul(iv(j+1),a[j]),c[k-j]) for j in range(min(3,k+1))),k+1))
                c.append(neg(div(isum(mul(mul(iv(j+1),a[j]),s[k-j]) for j in range(min(3,k+1))),k+1)))
            pr=[p];pi=[z]
            for k in range(K):
                sr,si=conv(s,pr,k),conv(s,pi,k);cr,ci=conv(c,pr,k),conv(c,pi,k)
                br,bi=mv(C,sr),mv(C,si);hr,hi=mv(A,pr[k]),mv(A,pi[k]);tr,ti=mv(Bm,cr),mv(Bm,ci)
                pr.append([div(add(add(a,b),c),120*(k+1)) for a,b,c in zip(br,hi,ti)])
                pi.append([div(add(a,neg(add(b,c))),120*(k+1)) for a,b,c in zip(bi,hr,tr)])
            final=[isum(seq[k][j] for k in range(K+1)) for seq in (pr,pi) for j in range(6)]
            mid=[(a+b)//2 for a,b in final];rad=sum(max(m-a,b-m) for m,(a,b) in zip(mid,final));roundsum+=F(rad,SCALE)
            p=[(x,x) for x in mid[:6]];z=[(x,x) for x in mid[6:]];err+=F(rad,SCALE)+tail;assert err<1 # norm of each center <2
        if (seg+1)%10==0:print('certified segments',seg+1,'state error upper',float(err),flush=True)
    pf=exact(p,z);D=q['d'];d0=F(str(quad(G*D,pf)));norm2=F(str(quad(G,pf)));t0=F(str(quad(G*(hc+4*sy.eye(6)),pf)))
    # Since true state normalized, |<O>_true-<O>_center|<=||O||(2+err)err.
    derr=F(1,2)*(2+err)*err
    # PSD quadratic form: sqrt(8) < 3. Triangle in positive semidefinite seminorm.
    tkupper=(sqrtup(max(t0,F(0)))+3*err)**2
    assert t0>=0 and tkupper<F(19,1000) and abs(d0-F('0.2449288201493057'))+derr<F(1,10**6)
    field=sum((b-a)**2/H/SUB for a,b in zip(nodes,nodes[1:]))
    data={'exact_field_functional':str(field),'field_functional':float(field),'method':'exact integer outward interval Taylor; unitary global error; exact rational initial residual','steps':240*SUB,'taylor_degree':K,'fixed_point_bits':100,'initial_error_upper':float(initial_err),'rounding_radius_sum':float(roundsum),'cauchy_tail_sum':float(240*SUB*tail),'final_state_error_upper':float(err),'D_center':float(d0),'D_error_upper':float(derr),'kinetic_excess_center':float(t0),'kinetic_excess_upper':float(tkupper),'target_D_error_upper':float(abs(d0-F('0.2449288201493057'))+derr),'exact_final_error_bound':str(err),'exact_D_interval':[str(d0-derr),str(d0+derr)],'exact_kinetic_excess_upper':str(tkupper),'all_assertions_passed':True}
    (out/'r14_control_certificate.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps({k:v for k,v in data.items() if not k.startswith('exact_')},indent=2),flush=True)
if __name__=='__main__':main()
