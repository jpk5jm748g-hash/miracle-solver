#!/usr/bin/env python3
"""R4 exact rational certificates. No external material data or device predictions.
All arithmetic used for inequalities is rational; floats are display only.
"""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json, platform, sys
from r3_certify import material, sq, PI, interval
OUT=Path(__file__).resolve().parents[1]/'verification'
a,L=material('.62','2.081')[2:]
# Supporting lines through t=0 and t=1; exact radicals outward-enclosed.
r0=sq(L*L+a*a)[0]; r1=sq((1-L)**2+a*a)[0]
assert 0<2*L+r0<2*L+sq(L*L+a*a)[1]<1
assert 0<2*L-1+r1<2*L-1+sq((1-L)**2+a*a)[1]<1
assert r1>=1-L
slo=-a/(r0*((L+r0)**2+a*a))
shi=-a/(r1*((r1-(1-L))**2+a*a))
f0=a/(L*L+a*a); f1=a/((1-L)**2+a*a)
Q0lo=f0+slo/3; Q0hi=f1-2*shi/3
assert 0<Q0lo<Q0hi<1/a
# Exact Laurent polynomials in z=exp(i phi/2). Only even sine powers occur.
def add(P,Q):
    R=P.copy()
    for n,c in Q.items(): R[n]=R.get(n,F(0))+c
    return {n:c for n,c in R.items() if c}
def scale(P,c): return {n:v*c for n,v in P.items() if v*c}
def mul(P,Q):
    R={}
    for i,a in P.items():
        for j,b in Q.items():R[i+j]=R.get(i+j,F(0))+a*b
    return {n:c for n,c in R.items() if c}
def power(P,n):
    R={0:F(1)}
    for _ in range(n):R=mul(R,P)
    return R
def trig_even(m,n,is_sin=False):
    assert n%2==0
    # Use add to handle m=0 correctly.
    P=add({m:F(1,2)},{-m:F(-1 if is_sin else 1,2)})
    return scale(power(P,n),(-1)**(n//2) if is_sin else 1)
def dm(p,q):
    assert p%2==q%2==0
    return F(factorial(p)*factorial(q),4**((p+q)//2)*factorial(p//2)*factorial(q//2)*factorial((p+q)//2+1))
def moment(n,m,a2,b2,vertical=False):
    R={}
    for j in range(0,n+1,2):
        c=F(comb(n,j))*a2**(j//2)*b2**((n-j)//2)*dm(j,n-j)
        R=add(R,scale(mul(trig_even(m,j,vertical),trig_even(m,n-j,not vertical)),c))
    return R
def avg(P):
    assert all(i%2==0 for i in P)
    return P.get(0,F(0))
def geometry(m,a2,b2):
    R=F(12); u2=moment(2,m,a2,b2); u4=moment(4,m,a2,b2); z2=moment(2,m,a2,b2,True); z4=moment(4,m,a2,b2,True)
    w=add(trig_even(2,4),trig_even(2,4,True))
    radial=add(add({0:R**4},scale(u2,10*R**2)),scale(u4,5))
    M2=(R**2+3*avg(u2)+avg(z2))/3
    M4=(avg(mul(w,radial))+avg(z4))/3
    assert M2>0 and M4>=M2*M2
    return M2,M4
# rv^3=144*pi for the matched volume 192*pi^2 nm^3.
# Integer rational upper radius, certified by cubing, tighter than 8 nm.
rvhi=F('7.676634');assert rvhi**3>144*PI[1]
k=2*PI[1]/F('520.9');t=k*rvhi; B=3*t*t/4+t**3/9
rho=1+B/a
rows=[]
for name,m,a2,b2 in [('untwisted',0,F(16),F(4)),('Mobius',1,F(16),F(4)),('full_twist',2,F(16),F(4)),('circular_torus',0,F(8),F(8))]:
    M2,M4=geometry(m,a2,b2)
    delta=k*k*sq(M4)[1]/2
    lo=a*(max(F(0),sq(Q0lo/a)[0]-delta/a)/rho)**2
    hi=min(1/a,a*(rho*sq(Q0hi/a)[1]+delta/a)**2+k*k*M2/a)
    assert 0<lo<hi<=1/a
    rows.append({'shape':name,'mean_coordinate_square_nm2':str(M2),'mean_coordinate_fourth_nm4':str(M4),'Q_V_six_direction_mean_fullwave':interval((lo,hi))})
# rank-deficient loss: 3-level Hamiltonian and exact Hermitian linear solve.
H=[[F(0),F(1),F(1)],[F(1),F(0),F(0)],[F(1),F(0),F(0)]]; K=[F(0),F(2),F(3)]; C=[F(0),F(2),F(0)]
pairs=[(0,1),(0,2),(1,2)]
def mat():return [[F(0) for j in range(3)] for i in range(3)]
def expand(v):
    R,I=mat(),mat()
    for i in range(3):R[i][i]=v[i]
    for k,(i,j) in enumerate(pairs):R[i][j]=R[j][i]=v[3+k]; I[i][j]=v[6+k];I[j][i]=-v[6+k]
    return R,I
def flatten(R,I):return [R[i][i] for i in range(3)]+[R[i][j] for i,j in pairs]+[I[i][j] for i,j in pairs]
def comm(X,i,j):return sum((H[i][l]*X[l][j]-X[i][l]*H[l][j] for l in range(3)),F(0))
def A(v):
    R,I=expand(v); AR,AI=mat(),mat()
    for i in range(3):
        for j in range(3):
            k=(K[i]+K[j])/2
            AR[i][j]=k*R[i][j]+comm(I,i,j)
            AI[i][j]=k*I[i][j]-comm(R,i,j)
    return flatten(AR,AI)
cols=[A([F(i==j) for i in range(9)]) for j in range(9)]
M=[list(x) for x in zip(*cols)]
def solve(rhs):
    T=[row.copy()+[F(b)] for row,b in zip(M,rhs)]
    for j in range(9):
        i=next(i for i in range(j,9) if T[i][j]); T[j],T[i]=T[i],T[j]
        z=T[j][j];T[j]=[v/z for v in T[j]]
        for i in range(9):
            if i!=j:
                z=T[i][j];T[i]=[v-z*w for v,w in zip(T[i],T[j])]
    v=[row[-1] for row in T];assert A(v)==list(rhs);return v
def principal(v):
    R,I=expand(v); d=[R[i][i] for i in range(3)]
    b=[R[i][j]**2+I[i][j]**2 for i,j in pairs]
    # Re(X12 X23 conj(X13))
    x,y=R[0][1],I[0][1]; z,w=R[1][2],I[1][2]; h,k=R[0][2],I[0][2]
    triple=(x*z-y*w)*h+(x*w+y*z)*k
    det=d[0]*d[1]*d[2]-d[2]*b[0]-d[1]*b[1]-d[0]*b[2]+2*triple
    return d+[d[i]*d[j]-s for (i,j),s in zip(pairs,b)]+[det]
ident=[F(1)]*3+[F(0)]*6
X=solve(ident); Q=solve(C+[F(0)]*6)
assert all(t>0 for t in principal(X));assert all(t>0 for t in principal(Q)); assert all(t>0 for t in principal([x-y for x,y in zip(ident,Q)]))
R,I=expand(X); m_bound=max(sum(abs(R[i][j])+abs(I[i][j]) for j in range(3)) for i in range(3)); assert m_bound>0
# Positive lower certificate for state 1 (dark instantaneous loss but coherent escape).
assert 0<Q[0]<1
# R2 time varying illumination optimum: exact lower witness and radical enclosure.
r=F(1,100);q=Cb=lam=kr=F(1);alpha=F(9,80);g_over_E=F(3,5)
Jlo,Jhi=[x-r for x in sq(r*r+r*q*Cb)]
S=lambda J:J+lam*(J+r)/(kr*(Cb-J/q))
eta_lo=g_over_E*alpha*Jlo/S(Jhi);eta_hi=g_over_E*alpha*Jhi/S(Jlo)
assert F('0.03039174948')<eta_lo<=eta_hi<F('0.03039174949') and eta_hi-eta_lo<F('1e-20')
# finite uncertainty penalty identity for C(t) not constant, illustrative two-point mean.
c1,c2=F(1,2),F(3,4);mu=(c1+c2)/2;var=((c1-mu)**2+(c2-mu)**2)/2
assert (1/c1+1/c2)/2-1/mu>=var/max(c1,c2)**3
# Open square periodic slab, normal incidence: exact Fourier multiplier bound.
pitch=F(40); thickness=F(8); wavelength=F('520.9')
Bper=max(k*thickness/2,pitch*pitch/(wavelength*wavelength-pitch*pitch))
M0=max(sq(L*L+a*a)[1],sq((1-L)**2+a*a)[1]); qlo=a/(M0+Bper)**2
Vlo,Vhi=192*PI[0]**2,192*PI[1]**2
Alo=2*PI[0]/wavelength*Vlo/pitch**2*qlo
Ahi=2*PI[1]/wavelength*Vhi/pitch**2/a
assert 0<Alo<Ahi<1
periodic={'pitch_nm':'40','thickness_upper_nm':'8','absorption_fraction':interval((Alo,Ahi)),'Q_V':interval((qlo,1/a)), 'retarded_operator_difference_upper':str(Bper)}
print('PERIODIC',float(Alo),float(Ahi), 'Q_V',float(qlo),float(1/a))
out={'scope':'exact arithmetic, nominal local Maxwell parameters and specified reduced kinetic/reactor models; no measured yield or shape ranking','environment':{'python':sys.version,'platform':platform.platform()},'static_six_direction_mean_Q_V':interval((Q0lo,Q0hi)),'retarded_volume_remainder_upper':str(B),'geometries':rows,'open_periodic':periodic,'rank_deficient_terminal':{'basis':'diagonal(3), real offdiagonal(12,13,23), imaginary upper offdiagonal(12,13,23)','H':[[str(x) for x in row] for row in H],'K':list(map(str,K)),'C':list(map(str,C)),'X':list(map(str,X)),'Q':list(map(str,Q)),'X_principal_minors':list(map(str,principal(X))),'Q_principal_minors':list(map(str,principal(Q))),'I_minus_Q_principal_minors':list(map(str,principal([x-y for x,y in zip(ident,Q)]))),'X_operator_norm_upper':str(m_bound),'initial_state_1_collection':str(Q[0]),'residual':'exact zero'},'reactor_arbitrary_bounded_long_time_optimum':interval((eta_lo,eta_hi))}
(OUT/'r4_exact.json').write_text(json.dumps(out,indent=2)+'\n')
print('STATIC',float(Q0lo),float(Q0hi))
for x in rows:print(x['shape'],x['mean_coordinate_square_nm2'],x['mean_coordinate_fourth_nm4'],x['Q_V_six_direction_mean_fullwave']['decimal'])
print('X',list(map(str,X)),'Q',list(map(str,Q)),'M',m_bound)
print('state 1',Q[0],float(Q[0]),'eta',float(eta_lo),float(eta_hi))
print('PASS: exact rational R4 certificates; no continuous field computed.')
