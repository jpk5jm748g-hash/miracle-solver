"""R11 independent-passive-port global optimization on archived rationalized K.
Scipy only proposes primal/dual witnesses; SymPy exact arithmetic certifies them.
No physical electromagnetic normalization or continuum error enclosure is inferred.
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
import sympy as S
D=Path(__file__).resolve().parents[1]/'data'
R=lambda x:S.Rational(str(x)); I=S.I

def evaluate(d):
    K=S.Matrix([[R(z[0])+I*R(z[1]) for z in row] for row in d['K']]);M=K[1:,1:]; k=K[1:,0];r=K[0,1:];g0=S.im(K[0,0]);l=I*r.conjugate().T;fac=R(d['fac']);
    P=[S.diag(1,0),S.diag(0,1)]; W=[(p*M-M.H*p)/(2*I) for p in P]; b=[p*k/(2*I) for p in P];
    mm=np.array(M,dtype=complex);kk=np.array(k,dtype=complex).ravel();rr=np.array(r,dtype=complex).ravel();ll=np.array(l,dtype=complex).ravel(); ww=[np.array(x,dtype=complex) for x in W];bb=[np.array(x,dtype=complex).ravel() for x in b];
    def dual(lam):
        A=-sum(lam[j]*ww[j] for j in range(2));B=ll/2+sum(lam[j]*bb[j] for j in range(2))
        if np.linalg.eigvalsh(A)[0]<1e-12:return 1e12
        return float(g0)+np.vdot(B,np.linalg.solve(A,B)).real
    opt=minimize(dual,[1.,1.],method='Nelder-Mead',bounds=[(.001,20.)]*2,options={'xatol':1e-12,'fatol':1e-13});
    def obj(z):
        u=np.linalg.solve(np.diag(z)-mm,kk);return -float(fac)*(float(g0)+(rr@u).imag)
    pr=minimize(obj,[0.,0.],method='BFGS',tol=1e-12)
    lam=[R(f'{x:.9f}') for x in opt.x];z=[R(f'{x:.9f}') for x in pr.x];
    A=-sum((lam[j]*W[j] for j in range(2)),S.zeros(2)); B=l/2+sum((lam[j]*b[j] for j in range(2)),S.zeros(2,1));
    assert all(a>=0 for a in lam);assert (A-A.H).applyfunc(S.simplify)==S.zeros(2) and S.re(A[0,0])>0 and S.simplify(A.det())>0
    up=S.simplify(fac*(g0+(B.H*A.inv()*B)[0]));u=(S.diag(*z)-M).inv()*k
    lo=S.simplify(fac*(g0+S.im((r*u)[0])));q=k+M*u
    assert all(S.simplify(S.im(S.conjugate(u[j])*q[j]))==0 for j in range(2));assert lo<=up and up-lo<R('1e-8')
    # Total passive joint ellipsoid support, independently enclose square root.
    A0=-(M-M.H)/(2*I);b0=k/(2*I);assert S.re(A0[0,0])>0 and S.simplify(A0.det())>0
    c=A0.inv()*b0;R2=S.simplify((b0.H*c)[0]);L2=S.simplify((l.H*A0.inv()*l)[0]);center=S.simplify(g0+S.im((r*c)[0])); rad=S.simplify(R2*L2)
    from math import isqrt
    scale=10**14;root_floor=isqrt(int(rad.p)*scale**2//int(rad.q));sl=S.Rational(root_floor,scale);su=sl+S.Rational(1,scale);assert sl**2<=rad<su**2
    jl=S.simplify(fac*(center+sl));ju=S.simplify(fac*(center+su));assert up<=ju
    return dict(grid=d['grid'],lambda_exact=list(map(str,lam)),reactive_load_exact=list(map(str,z)),lower_exact=str(lo),upper_exact=str(up),lower=float(lo),upper=float(up),gap=float(up-lo),joint_lower_exact=str(jl),joint_upper_exact=str(ju),joint_lower=float(jl),joint_upper=float(ju),electrical_block_det_exact=str(S.simplify(A.det())),terminal_drive=[[float(S.re(v)),float(S.im(v))] for v in u],scope='archived decimal finite response; arbitrary passive diagonal load at one frequency, no physical Maxwell gain')
if __name__=='__main__':
    rows=[evaluate(json.loads((D/f'r10_fullport_{div}.json').read_text())) for div in [32,64]]
    (D/'r11_ports.json').write_text(json.dumps(rows,indent=2));
    for r in rows:print(r['grid'],r['lower'],r['upper'],r['gap'],r['joint_lower'],r['joint_upper'],r['reactive_load_exact'])
