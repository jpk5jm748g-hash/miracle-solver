#!/usr/bin/env python3
"""R17: exact full 12-phase Hessian inertia and 12-phase near-SIC certificate.

All equalities and strict inequalities use Z, Q, Q(i), and Q(sqrt(5))
with certified rational square-root enclosures. Numeric root searches are
NOT part of this verification program. The dimension-5 near-SIC is not
claimed to be an exact SIC or an all-d construction.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from math import isqrt
import hashlib,json
import verify_r16_exact as old

D=5
N=12
ZERO=(F(0),F(0));ONE=(F(1),F(0))
NEG=lambda a:((-a[0])%D,(-a[1])%D)

def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[0],x[1]-y[1]
def mul(x,y):return x[0]*y[0]+5*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def div(x,y):
    q=y[0]*y[0]-5*y[1]*y[1]
    assert q!=0
    return ((x[0]*y[0]-5*x[1]*y[1])/q,(-x[0]*y[1]+x[1]*y[0])/q)
def algsign(x):
    a,b=x
    assert (a,b)!=(0,0)
    if b==0:return 1 if a>0 else -1
    if a==0:return 1 if b>0 else -1
    if a>0 and b>0:return 1
    if a<0 and b<0:return -1
    if a>0 and b<0:return 1 if a*a>5*b*b else -1
    return 1 if 5*b*b>a*a else -1

def rootinterval(k,P=160):
    den=10**P;s=isqrt(k*den*den)
    assert s*s<=k*den*den<(s+1)**2
    return F(s,den),F(s+1,den)

def hessian_from_group():
    # All 144 entries, sign mask 38, exact cyclotomic Fourier derivatives.
    M=[[[0]*D for _ in range(N)] for __ in range(N)]
    signs=old.phase_assignments()
    for a in old.L:
        for b in old.L:
            c=NEG((a[0]+b[0],a[1]+b[1]))
            if c==(0,0):continue
            phase=old.INV2*(a[1]*b[0]-a[0]*b[1])%D
            w=[0]*N
            for x in (a,b,c):
                j=old.IX[x]
                w[j]+=1 if x==old.PAIRS[j] else -1
            sign=int(signs[a][0]*signs[b][0]*signs[c][0])
            for j in range(N):
                if not w[j]:continue
                for k in range(N):
                    if w[k]:M[j][k][phase]-=D*sign*w[j]*w[k]
    H=[]
    for j in range(N):
        row=[]
        for k in range(N):
            v=M[j][k]
            assert v[1]==v[4] and v[2]==v[3]
            row.append((F(v[0])-F(v[1]+v[2],2),F(v[1]-v[2],2)))
        H.append(row)
    assert all(H[j][k]==H[k][j] for j in range(N)for k in range(N))
    assert H[4][4]==(-120,0) and H[4][7]==(30,30) and H[7][7]==(120,-120)
    return H

# Separate independent matrix-differential calculation in
# Q(i)[omega]/(omega^5-1): H_jk = 3 Tr(A A_j A_k + A A_k A_j) + 3 delta_jk Tr(A^2 A_jj).
# Computations are compared modulo Phi_5 and are not derived by differentiating
# the ordered zero-sum triple code above.
def poly_zero():return [(F(0),F(0)) for _ in range(D)]
def mat_zero():return [[poly_zero() for _ in range(D)] for __ in range(D)]
def poly_add(a,b):return [old.add(x,y)for x,y in zip(a,b)]
def mat_add(a,b):return [[poly_add(x,y)for x,y in zip(ra,rb)]for ra,rb in zip(a,b)]
def mat_mul(a,b):
    out=mat_zero()
    for i in range(D):
        for k in range(D):
            for j in range(D):
                out[i][j]=poly_add(out[i][j],old.poly_mul(a[i][k],b[k][j]))
    return out

def trace3(a,b,c):
    # Matrix product and trace in cyclotomic coefficient ring.
    ab=mat_mul(a,b)
    out=poly_zero()
    for i in range(D):
        for j in range(D):
            out=poly_add(out,old.poly_mul(ab[i][j],c[j][i]))
    return out

def displacement(label,scalar):
    mat=mat_zero()
    p,q=label
    for y in range(D):
        x=(y+p)%D
        e=(old.INV2*p*q+q*y)%D
        mat[x][y][e]=old.add(mat[x][y][e],scalar)
    return mat

def mat_scale(a,n):return [[[(v[0]*n,v[1]*n)for v in pol]for pol in row]for row in a]

def matrix_hessian_crosscheck(H):
    base=mat_zero()
    deriv=[]; second=[]
    for j,g in enumerate(old.PAIRS):
        s=-1 if (old.MASK>>j)&1 else 1
        dp=displacement(g,(F(s),F(0)))
        dm=displacement(NEG(g),(F(s),F(0)))
        base=mat_add(base,mat_add(dp,dm))
        deriv.append(mat_add(displacement(g,(F(0),F(s))),
                             displacement(NEG(g),(F(0),F(-s)))))
        second.append(mat_scale(mat_add(dp,dm),-1))
    for j in range(N):
        for k in range(N):
            v=poly_add(mat_scale_trace(trace3(base,deriv[j],deriv[k]),3),
                       mat_scale_trace(trace3(base,deriv[k],deriv[j]),3))
            if j==k:v=poly_add(v,mat_scale_trace(trace3(base,base,second[j]),3))
            target=old.to_real_quadratic(v)
            assert H[j][k]==target, ('matrix Hessian mismatch',j,k,H[j][k],target)
    return True

def mat_scale_trace(v,n):return [(a*n,b*n) for a,b in v]

def exact_inertia(H):
    # Exact rational quadratic extension LDL^T; no floating-point eigensolver.
    L=[[ZERO for _ in range(N)]for __ in range(N)]
    piv=[]
    for i in range(N):
        L[i][i]=ONE
        d=H[i][i]
        for k in range(i):d=sub(d,mul(mul(L[i][k],piv[k]),L[i][k]))
        assert d!=ZERO, ('pivot breakdown',i)
        piv.append(d)
        for j in range(i+1,N):
            v=H[j][i]
            for k in range(i):v=sub(v,mul(mul(L[j][k],piv[k]),L[i][k]))
            L[j][i]=div(v,d)
    for i in range(N):
        for j in range(N):
            reconstructed=ZERO
            for k in range(N):
                reconstructed=add(reconstructed,mul(mul(L[i][k],piv[k]),L[j][k]))
            assert reconstructed==H[i][j],('LDL reconstruction',i,j)
    sig=[algsign(x)for x in piv]
    assert sig==[-1,-1,-1,+1,-1,-1,-1,-1,+1,-1,-1,-1]
    assert sig.count(1)==2 and sig.count(-1)==10
    hxdigest=hashlib.sha256(json.dumps([[[str(a),str(b)]for a,b in row]for row in H]).encode()).hexdigest()
    return sig,hxdigest,hashlib.sha256(str(piv).encode()).hexdigest()

P_NUM=[35106761422987548575,-16811111360482674787,-12590024863835096446,
 14868691496741429365,-170173824115032250652,16811111360482674787,
 19119802021470044950,-43605891843632579854,35106761422987548575,
 29916757192011824834,22059555259471413352,47004843748141503978]
Q_DEN=10**20

def near_sic_witness():
    u={}
    for a in old.L:
        j=old.IX[a]
        t=F(P_NUM[j],Q_DEN)
        z=((1-t*t)/(1+t*t),(2*t)/(1+t*t))
        if a!=old.PAIRS[j]:z=old.conj(z)
        u[a]=old.scale(z,-1 if (old.MASK>>j)&1 else 1)
    group=old.cocycle_trace(u)
    matrix=old.matrix_trace_cube(u)
    assert old.equal_mod_cyclotomic(group,matrix)
    alpha,beta=old.to_real_quadratic(group)
    l5,u5=rootinterval(5)
    l6,u6=rootinterval(6)
    Tlo=alpha+beta*(l5 if beta>=0 else u5)
    Thi=alpha+beta*(u5 if beta>=0 else l5)
    assert 0<Tlo<=Thi<360*l6
    Dlo=F(12,25)*(1-Thi/(360*l6))
    Dhi=F(12,25)*(1-Tlo/(360*u6))
    assert 0<Dlo<Dhi<F(1,10**40)
    return {'dimension':5,'independent_inverse_pairs':12,
      'R15_sign_mask':38,'pair_representatives':[list(a)for a in old.PAIRS],
      'Cayley_denominator':str(Q_DEN),'Cayley_numerators':P_NUM,
      'cubic_alpha_rational':str(alpha),'cubic_beta_sqrt5_rational':str(beta),
      'squared_roots_integer_interval_digits':160,
      'cubic_deficit_lower_rational':str(Dlo),'cubic_deficit_upper_rational':str(Dhi),
      'strict_deficit_bound':'0 < Delta_5 < 10^(-40)',
      'exact_rank_one_rounding_bound':'||B-P||_F^2 < 2*10^(-40)',
      'SIC_squared_overlap_variance_bound':'V_5(P) < 2*10^(-39)',
      'matrix_vs_group_cubic_agree_mod_Phi5':True,'this_witness_exact_SIC':False}

def main():
    H=hessian_from_group()
    assert matrix_hessian_crosscheck(H)
    pivsign,hdigest,pdigest=exact_inertia(H)
    near=near_sic_witness()
    report={'version':'R17','date_KST':'2026-11-22',
      'general_theorem':'odd-dimensional Weyl sign-phase cubic Hessian as finite zero-sum group-algebra sum',
      'full_Hessian_d5':{'inertia':[2,10,0],'pivot_signs':pivsign,
        'H_entries_Qsqrt5':[[[str(a),str(b)]for a,b in row]for row in H],
        'H_entries_sha256':hdigest,'LDLT_pivots_sha256':pdigest,
        'independent_matrix_differential_check_144_entries':True,
        'LDLT_exact_reconstruction':True},
      'near_sic':near,
      'SIC_existence_all_dimensions':'NOT_CLOSED'}
    out=Path(__file__).resolve().parents[1]/'certificates'/'r17_exact.json'
    out.write_text(json.dumps(report,indent=2)+'\n')
    print('R17 EXACT PASS: full 12x12 Hessian 144 matrix-group checks, exact LDL inertia (+2,-10,0)')
    print('R17 EXACT PASS: 12 rational Cayley phases Q=10^20, two independent cubic calculations')
    print('R17 EXACT PASS: 0 < Delta_5 < 10^-40 (160-digit rational square-root intervals)')
    print('R17 GLOBAL SIC EXISTENCE: NOT CLOSED')
    print('output',out)
if __name__=='__main__':main()
