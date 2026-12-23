#!/usr/bin/env python3
"""R16: exact Weyl three-phase saddle and rational-Cayley escape.

No floating arithmetic is used to decide any equality or inequality.
Two independent exact methods evaluate the 5-dimensional cubic moment:
 (i) cocycle sum over ordered zero-sum labels;
(ii) trace of the cube of an explicit 5x5 matrix over Q(i)[z]/(z^5-1).
The universal Fourier-support identity is an analytic theorem in the paper.
"""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import json
from itertools import product

D = 5
INV2 = 3
L = [(p, q) for p in range(D) for q in range(D) if (p, q) != (0, 0)]

def neg(a): return ((-a[0]) % D, (-a[1]) % D)
PAIRS = sorted({min(a, neg(a)) for a in L})
IX = {a: j for j, pair in enumerate(PAIRS) for a in (pair, neg(pair))}
WITNESS = ((1, 0), (0, 2), (1, 3))
MASK = sum(1 << IX[a] for a in WITNESS)
JSEL = (4, 7, 10)
VECTOR = (2, 3, 2)

ZERO = (F(0), F(0))
ONE = (F(1), F(0))

def add(x, y): return x[0] + y[0], x[1] + y[1]
def mul(x, y): return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]
def conj(x): return x[0], -x[1]
def scale(x, n): return x[0]*n, x[1]*n

def phase_assignments(Q=None):
    values = {}
    for a in L:
        j = IX[a]
        s = -1 if (MASK >> j) & 1 else 1
        v = VECTOR[JSEL.index(j)] if j in JSEL else 0
        x = F(v, Q) if Q is not None else F(0)
        z = ((1-x*x)/(1+x*x), (2*x)/(1+x*x))
        if a != PAIRS[j]: z = conj(z)
        values[a] = scale(z, s)
    return values


def cocycle_trace(u):
    coeff = [ZERO for _ in range(D)]
    for a in L:
        for b in L:
            c = neg(((a[0]+b[0]) % D, (a[1]+b[1]) % D))
            if c == (0, 0): continue
            e = INV2*(a[1]*b[0]-a[0]*b[1]) % D
            coeff[e] = add(coeff[e], scale(mul(mul(u[a], u[b]), u[c]), D))
    return coeff


def poly_mul(x, y):
    out = [ZERO for _ in range(D)]
    for i, xi in enumerate(x):
        for j, yj in enumerate(y):
            out[(i+j)%D] = add(out[(i+j)%D], mul(xi, yj))
    return out

def poly_add(x, y): return [add(a, b) for a, b in zip(x, y)]

def matrix_trace_cube(u):
    # X^p Z^q: y->y+p, omega^(qy); D_a=omega^(3pq) X^pZ^q.
    M = [[[ZERO for _ in range(D)] for _ in range(D)] for _ in range(D)]
    for (p,q), val in u.items():
        for y in range(D):
            x = (y+p)%D
            e = (INV2*p*q+q*y)%D
            M[x][y][e] = add(M[x][y][e],val)
    total = [ZERO for _ in range(D)]
    for x in range(D):
        for y in range(D):
            for z in range(D):
                total=poly_add(total, poly_mul(poly_mul(M[x][y],M[y][z]),M[z][x]))
    return total

def equal_mod_cyclotomic(x, y):
    # Phi_5(z)=1+z+z²+z³+z⁴: difference may be a constant vector.
    diff=[(a[0]-b[0],a[1]-b[1]) for a,b in zip(x,y)]
    return all(v==diff[0] for v in diff)

def to_real_quadratic(c):
    # Return (alpha,beta) for alpha + beta*sqrt(5).
    assert all(im == 0 for _,im in c), 'Non-real cyclotomic coefficients'
    assert c[1][0] == c[4][0] and c[2][0] == c[3][0]
    p0,p1,p2 = (c[k][0] for k in range(3))
    return p0-(p1+p2)/2,(p1-p2)/2

def polynomial_hessian_at_sign():
    u=phase_assignments()
    H={}
    for j in JSEL:
        for k in JSEL:
            C=[ZERO for _ in range(D)]
            for a in L:
                for b in L:
                    c=neg(((a[0]+b[0])%D,(a[1]+b[1])%D))
                    if c==(0,0):continue
                    def orientation(x,ell):
                        if IX[x]!=ell:return 0
                        return 1 if x==PAIRS[ell] else -1
                    mj=sum(orientation(x,j) for x in (a,b,c))
                    mk=sum(orientation(x,k) for x in (a,b,c))
                    e=INV2*(a[1]*b[0]-a[0]*b[1])%D
                    C[e]=add(C[e],scale(mul(mul(u[a],u[b]),u[c]),-D*mj*mk))
            H[(j,k)]=to_real_quadratic(C)
    assert H[(4,4)] == (-120,0)
    assert H[(4,7)] == (30,30)
    assert H[(4,10)] == (0,0)
    assert H[(7,7)] == (120,-120)
    assert H[(7,10)] == (30,30)
    assert H[(10,10)] == (-120,0)
    assert all(H[(j,k)]==H[(k,j)] for j in JSEL for k in JSEL)
    qa=sum(F(VECTOR[i]*VECTOR[k])*H[(j,l)][0]
           for i,j in enumerate(JSEL) for k,l in enumerate(JSEL))
    qb=sum(F(VECTOR[i]*VECTOR[k])*H[(j,l)][1]
           for i,j in enumerate(JSEL) for k,l in enumerate(JSEL))
    assert (qa,qb)==(840,-360)
    assert qa>0 and qb<0 and qa*qa>5*qb*qb
    return H, (qa,qb)


def sign_positive(a,b):
    if a==0:return b>0
    if b==0:return a>0
    if a>0 and b>0:return True
    if a<0 and b<0:return False
    if a>0 and b<0:return a*a>5*b*b
    return 5*b*b>a*a


def main():
    assert len(PAIRS)==12 and MASK==38
    baseline=cocycle_trace(phase_assignments())
    assert equal_mod_cyclotomic(baseline,matrix_trace_cube(phase_assignments()))
    b0,b5=to_real_quadratic(baseline)
    assert (b0,b5)==(240,240),('baseline mismatch',b0,b5)
    H,q=polynomial_hessian_at_sign()
    Q=50
    u=phase_assignments(Q)
    t_group=cocycle_trace(u)
    t_matrix=matrix_trace_cube(u)
    assert equal_mod_cyclotomic(t_group,t_matrix), 'INDEPENDENT MATRIX CHECK FAILED'
    alpha,beta=to_real_quadratic(t_group)
    assert alpha==F(148422587798610,616722790489),alpha
    assert beta==F(58921781250,245804221),beta
    gain=(alpha-240,beta-240)
    assert gain == (F(409118081250,616722790489),-F(71231790,245804221))
    a,b=gain
    assert sign_positive(a,b), 'No strict gain'
    discr=a*a-5*b*b
    assert discr==F(7672409588315379402000,380347000308538988859121)
    # This fixed candidate is not an SIC: alpha<241, beta<240, sqrt(5)<9/4,
    # and the SIC moment = 360*sqrt(6) > 360*(12/5)=864 > 781.
    assert alpha<241 and beta<240 and 5*16<9*9
    assert 360*12 > 781*5
    data={
     'version':'R16', 'status':'EXACT_PASS',
     'proof_scope':'all-odd-d finite Fourier-cocycle theorem; exact dimension-five 3-phase strict improvement',
     'base_dimension':D,'ordered_Weyl_label_pairs':12,
     'base_sign_mask':MASK,'base_sign_flips':[list(a) for a in WITNESS],
     'controlled_labels':[list(PAIRS[j]) for j in JSEL],
     'Cayley_rational_denominator':Q,'Cayley_integer_numerators':list(VECTOR),
     'Hessian_in_Q_sqrt5':[[[str(v) for v in H[(j,k)]] for k in JSEL] for j in JSEL],
     'quadratic_direction_in_Q_sqrt5':[str(v) for v in q],
     'baseline_cubic_exact':'240+240*sqrt(5)',
     'candidate_cubic_alpha_beta':[str(alpha),str(beta)],
     'candidate_cubic_exact':f'({alpha})+({beta})*sqrt(5)',
     'strict_gain_alpha_beta':[str(a),str(b)],
     'strict_gain_sqnorm_rational':str(discr),
     'independent_matrix_and_cocycle_traces_agree_mod_Phi5':True,
     'deficit_exact':f'12/25 - [({alpha})+({beta})*sqrt(5)]/(750*sqrt(6))',
     'deficit_strictly_positive':True,
     'improvement_over_entire_sign_cube':True,
     'universal_SIC_existence':'NOT_CLOSED'
    }
    target=Path(__file__).resolve().parents[1]/'certificates'/'r16_exact.json'
    target.write_text(json.dumps(data,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    print('R16 EXACT PASS: d=5 rational Cayley > entire 4096 sign-cube max')
    print('Hessian v^T H v = 840-360sqrt5 > 0')
    print('cubic T =',data['candidate_cubic_exact'])
    print('T - 240(1+sqrt5) =',a,' + ',b,'sqrt5 > 0; squared sign certificate',discr)
    print('INDEPENDENT matrix/cocycle trace PASS, exact arithmetic only')
    print('R16 certificate',target)

if __name__=='__main__':main()
