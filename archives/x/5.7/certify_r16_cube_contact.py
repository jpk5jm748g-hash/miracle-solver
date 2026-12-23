#!/usr/bin/env python3
"""A posteriori unitary-defect enclosure for the spinful cube.
The candidate consists of IEEE binary64 polynomial coefficients; scalar interpolation
uses outward fixed-point intervals, spatial products use conservative normwise
IEEE-754 error allowances. The initial vector is the normalized coupled projected ground candidate from R9.
No material ground-state or thermodynamic phase assertion.
"""
import math,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as sy
from scipy.integrate import DOP853
from verify_r6 import model,ground,ham
from certify_r7_control import iv,add,neg,mul,div,isum,SCALE,Z
OUT=Path('results')
def atan_inv(n):
    terms=[F((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(100)]
    a=sum(terms);b=a+F(1,201*n**201);return a,b
pa,pb=atan_inv(5);qa,qb=atan_inv(239);PI=(iv(16*pa-4*qb)[0],iv(16*pb-4*qa)[1]);r=math.isqrt((SCALE*SCALE)//2);INV=(r,r+1)
def trig(x):
    assert max(abs(v) for v in x)<=12*SCALE
    xx=neg(mul(x,x));s=st=x;c=ct=iv(1)
    for j in range(1,80):
        st=div(mul(st,xx),(2*j)*(2*j+1));ct=div(mul(ct,xx),(2*j-1)*(2*j));s=add(s,st);c=add(c,ct)
    assert F(12)**160/math.factorial(160)<F(1,SCALE)
    return (s[0]-1,s[1]+1),(c[0]-1,c[1]+1)
def expneg(x):
    assert x[0]>=-4*SCALE and x[1]<=0
    v=a=iv(1)
    for j in range(1,80):v=div(mul(v,x),j);a=add(a,v)
    assert F(4)**80/math.factorial(80)<F(1,SCALE)
    return a[0]-1,a[1]+1
V=sy.Matrix([[sy.Rational(j,8)**k for k in range(9)] for j in range(9)]).inv();VI=[[iv(F(str(V[k,j]))) for j in range(9)] for k in range(9)]
def q_iv(t,amp):
    if amp==0:return INV
    z=F(t)-1;env=expneg(iv(-z*z/F(8,25)));s,_=trig(mul(PI,iv(F(t)/2)));_,c=trig(iv(F('11.538314')*z));a=mul(iv(amp),mul(env,mul(mul(s,s),c)));sa,ca=trig(a);return mul(INV,add(ca,neg(sa)))
def coeffs(t0,h,amp):
    if amp==0:vals=[INV]+[Z]*8
    else:
        samples=[q_iv(t0+h*F(j,8),amp) for j in range(9)];vals=[isum(mul(v,s) for v,s in zip(row,samples)) for row in VI]
    c=[float(F(a+b,2*SCALE)) for a,b in vals];err=sum(max(abs(F(x)-F(a,SCALE)),abs(F(x)-F(b,SCALE))) for x,(a,b) in zip(c,vals));return c,float(err)*(1+1e-8)+1e-150

def norm(v):
    # <= 5*44100+2 elementary operations in the nonnegative sum; the
    # inflation 1e-9 exceeds gamma_250000. Subnormal absolute allowance.
    x=np.asarray(v);return float(np.sqrt(np.sum(x.real*x.real+x.imag*x.imag,dtype=np.float64)))*(1+1e-9)+1e-150

def main():
    n=8;g=.01;T=2.;U=12.;m=model((2,2,2),4,4,U=U,twists=[0,0,0]);mt=model((2,2,2),4,4,U=U,twists=[np.pi/2]*3);d=m['dim'];C=m['hc'].real.tocsr();Tp=m['Tper'].real.tocsr();diag=m['Hu'].diagonal().real
    for A in (C,Tp):assert np.array_equal(A.data,np.rint(A.data))
    r2=math.sqrt(.5);assert abs(F(r2)-F(INV[0],SCALE))<F(1,10**15)
    # Twists on length-two links: two directed physical links; the real
    # integer matrices are multiplied by 1/sqrt(2), with Hs=-Hc.
    for A,B in ((mt['hc'],r2*C),(mt['hs'],-r2*C),(mt['Tper'],r2*Tp)):
        z=A-B;assert max(abs(z.data),default=0)<1e-14
    X=np.array([[(u>>j&1)+(v>>j&1)-1 for j in range(n)] for u,v in m['states']],float)
    # Exact row/column bounds (symmetric real matrices and diagonal/phonon terms).
    rc=float(np.max(np.asarray(abs(C).sum(axis=1))));rt=float(np.max(np.asarray(abs(Tp).sum(axis=1))));assert rc<=32 and rt<=64 and max(diag)<=48
    assert max(np.diff(C.indptr))<=32 and max(np.diff(Tp.indptr))<=64
    # Each B, C row/column sum <256 and <=128 terms. Each product uses <1024
    # real operations per row, rounded input coefficients differ by <1e-14.
    # gamma_1024*256 + 128e-14 < 1e-9, so ||fl(Mv)-Mv|| <=1e-9||v||
    # (plus subnormal allowance). Residual vector combination similarly.
    p0=np.load(OUT/'r9_ground_candidate.npy').astype(complex);D=m['D'];assert p0.shape==(d*9,) and abs(norm(p0)-1)<1.5e-9
    def Cmv(v):return (C@v.reshape(d,9)).ravel()
    def Bmv(v):
        v=v.reshape(d,9);z=r2*(Tp@v)+diag[:,None]*v;z[:,1:]+=v[:,1:]+g*X*v[:,0,None];z[:,0]+=g*np.sum(X*v[:,1:],axis=1);return z.ravel()
    def run(amp):
        ampF=F(str(amp));
        def rhs(t,v):
            A=amp*np.exp(-(t-1)**2/.32)*np.sin(np.pi*t/2)**2*np.cos(11.538314*(t-1));q=r2*(np.cos(A)-np.sin(A));return -1j*(Bmv(v)+q*Cmv(v))
        solver=DOP853(rhs,0.,p0,T,rtol=3e-11,atol=3e-13,max_step=.0125);err=3e-9;prev=p0.copy();nsteps=0;defects=0.;jumps=0.;interp=0.;rounds=0.
        while solver.status=='running':
            solver.step();assert solver.status!='failed';sol=solver.dense_output();ta=F(float(sol.t_old));tb=F(float(sol.t));hh=tb-ta;h=float(hh);assert F(h)==hh and 0<h<=.012500000000001
            # Define the candidate polynomial to have exactly these stored binary64 coefficients.
            P=[np.zeros_like(p0)]
            for i,f in enumerate(reversed(sol.F)):
                P[0]=P[0]+f
                if i%2==0:P=[np.zeros_like(p0)]+P
                else:P=[P[0]]+[P[j]-P[j-1] for j in range(1,len(P))]+[-P[-1]]
            P[0]=P[0]+sol.y_old;assert len(P)==8
            ns=[norm(x) for x in P];ps=sum(ns)*(1+1e-8);ds=sum(j*ns[j] for j in range(1,8))*(1+1e-8)
            jump=norm(P[0]-prev)+1e-9*(ps+norm(prev));jumps+=jump
            # h-rescaled Schrödinger defect: r = p' + i h H p.
            q,qe=coeffs(ta,hh,ampF);qs=sum(abs(x) for x in q)*(1+1e-8);BP=[Bmv(x) for x in P];CP=[Cmv(x) for x in P]
            defect=0.
            for k in range(16):
                v=np.zeros_like(p0)
                if k<8:v+=BP[k]
                for j in range(9):
                    if 0<=k-j<8:v+=q[j]*CP[k-j]
                r=1j*h*v
                if k<7:r+=(k+1)*P[k+1]
                defect+=norm(r)/(k+1)
            # |q(z)|<16 on radius .1 about any real time in [0,2].
            # Equidistant 9-node interpolation product <= h^9/512.
            rem=0. if amp==0 else 16*(h/.1)**9/512*(1+1e-8)
            inter=h*256*ps*(qe+rem);arithmetic=1e-9*(ds+h*257*ps*(1+qs))+h*1e-9*ps*(1+qs)+1e-140
            # Store rounded endpoint; include exact sum-to-rounded jump in next bound.
            prev=sum(P);ep=1e-9*ps
            err+=(jump+defect+inter+arithmetic+ep)*(1+1e-8);defects+=defect;interp+=inter;rounds+=arithmetic+ep;nsteps+=1
        # Compare the final polynomial endpoint to the independent solver endpoint.
        err+=(norm(prev-solver.y)+1e-9*(norm(prev)+norm(solver.y)))*(1+1e-8);err*=1+1e-8
        v=solver.y.reshape(d,9);dv=float(D@np.sum(abs(v)**2,axis=1));do=.5*(2+err)*err+1e-9
        # K=-C/sqrt(2) in the zero-phase twisted cube, per site.
        kc=float((-r2/n)*np.vdot(solver.y,Cmv(solver.y)).real)
        # ||K/n|| <= 4 by the exact integer row bound on C and 1/sqrt(2)<1.
        # The matrix-vector product and nonnegative absolute dot-product sum
        # use the same conservative normwise IEEE-754 model as the R9 replay.
        ke=4*(2+err)*err+1e-7
        out=dict(amplitude=amp,steps=nsteps,state_error_upper=err,D_center=dv,D_error_upper=do,K_center=kc,K_projected_error_upper=ke,defect_integral_sum=defects,interpolation_error_sum=interp,jump_error_sum=jumps,roundoff_allowance_sum=rounds)
        print(out,flush=True);assert err<1e-4;return out
    p=run(.42);q=run(0.);gnd=json.loads((OUT/'r9_ground.json').read_text()); cut=gnd['each_evolution_cutoff_state_bound']; init=gnd['ground_state_distance_bound']; center=p['D_center']-q['D_center'];err=(p['D_error_upper']+q['D_error_upper']+2*(cut+init))*(1+1e-8);lo=center-err;hi=center+err;assert lo>0
    # Conservative full state error (cutoff and exact ground mismatch) for each arm.
    # Exact rational arithmetic for final contact interval, rounding historical
    # float certificates upward (the stored bound is comfortably below these).
    assert cut<.002311 and init<.00007034 and p['state_error_upper']<.00005360 and q['state_error_upper']<.000001452
    fc=F('.002311')+F('.00007034'); e1=fc+F('.00005360'); e0=fc+F('.000001452')
    E=4*((2+e1)*e1+(2+e0)*e0)+F('0.0000002')
    kdiff=F(str(p['K_center']))-F(str(q['K_center'])); klo,khi=kdiff-E,kdiff+E
    assert khi<0
    out=dict(pump=p,no_pump=q,each_cutoff_state_bound=cut,ground_state_distance_bound=init,full_D_difference_interval=[lo,hi],full_contact_difference_interval=[float(klo),float(khi)],exact_contact_difference_interval=[str(klo),str(khi)],contact_error_upper=float(E),scope='full coupled ground in specified finite cube, exact decimal Hamiltonian and analytic interval interpolation; normwise IEEE-754 assumptions',all_assertions_passed=True)
    (OUT/'r16_cube_contact.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
