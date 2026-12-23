#!/usr/bin/env python3
"""R62 independent endpoint-angle/path and FULL PHYSICAL unary-clock audits.
Does not assume any Quantum PCP constant-gap reduction.
Includes exact matrix correction: R60/R61 numerical scripts used the union
projector for a=2 ancillas rather than the literal sum of two local penalties.
"""
from __future__ import annotations
import json, math
from fractions import Fraction
from functools import reduce
from pathlib import Path
import numpy as np
import sympy as sp
HERE=Path(__file__).resolve().parent

def kron(*factors): return reduce(np.kron,factors)
I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],dtype=complex)
Had=np.array([[1,1],[1,-1]],dtype=complex)/math.sqrt(2)
P0=np.diag([1,0]).astype(complex)
P1=np.diag([0,1]).astype(complex)
WORK=np.eye(8,dtype=complex)
U1=kron(I2,Had,I2)
Uyes=kron(I2,X,I2)
U2=WORK.copy()
for k in range(8):
    if (k>>1)&1:
        U2[k,k]=0
        U2[k^1,k]=1
assert np.linalg.norm(U1@U2-U2@U1)>0.01
ACTUAL_ANC=kron(I2,P1,I2)+kron(I2,I2,P1)
Q_ANC=WORK-kron(I2,P0,P0)
REJECT=kron(I2,I2,P0)
assert np.min(np.linalg.eigvalsh(ACTUAL_ANC-Q_ANC))>=-1e-12
assert np.max(np.linalg.eigvalsh(ACTUAL_ANC-Q_ANC))>0.99

def build_physical(T:int, yes:bool=False):
    assert T>=2
    gates=[Uyes if yes else U1,U2]+[WORK]*(T-2)
    clocksize=2**T
    dim=clocksize*8
    Hc=np.zeros((dim,dim),dtype=complex)
    Hp=np.zeros_like(Hc)
    Hin=np.zeros_like(Hc)
    Hout=np.zeros_like(Hc)
    legal=[]
    for c in range(clocksize):
        bits=[(c>>(T-i-1))&1 for i in range(T)]
        if bits==[1]*sum(bits)+[0]*(T-sum(bits)):
            legal.append(c)
        Hc[8*c:8*(c+1),8*c:8*(c+1)]=sum(bits[j]==0 and bits[j+1]==1 for j in range(T-1))*WORK
        if bits[0]==0:
            Hin[8*c:8*(c+1),8*c:8*(c+1)]=ACTUAL_ANC
        if bits[-1]==1:
            Hout[8*c:8*(c+1),8*c:8*(c+1)]=REJECT
    for t in range(1,T+1):
        gate=gates[t-1];flip=1<<(T-t)
        for c in range(clocksize):
            bit=[(c>>(T-i-1))&1 for i in range(T)]
            left=1 if t==1 else bit[t-2]
            right=0 if t==T else bit[t]
            if left==1 and bit[t-1]==0 and right==0:
                d=c|flip
                Hp[8*c:8*(c+1),8*c:8*(c+1)]+=WORK/2
                Hp[8*d:8*(d+1),8*d:8*(d+1)]+=WORK/2
                Hp[8*d:8*(d+1),8*c:8*(c+1)]-=gate/2
                Hp[8*c:8*(c+1),8*d:8*(d+1)]-=gate.conj().T/2
    H=Hc+Hp+Hin+Hout
    Plegal=np.zeros_like(H)
    for c in legal:Plegal[8*c:8*(c+1),8*c:8*(c+1)]=WORK
    assert len(legal)==T+1
    for B in [Hc,Hp,Hin,Hout]:
        assert np.linalg.norm(B-B.conj().T)<1e-11
        assert np.linalg.norm(B@Plegal-Plegal@B)<1e-11
    # Exact work-history projection, not a projection onto a code subsector
    hist=np.zeros((dim,8),complex)
    cum=WORK.copy()
    for t in range(T+1):
        if t: cum=gates[t-1]@cum
        c=sum(1<<(T-i-1) for i in range(t))
        hist[8*c:8*(c+1),:]=cum/math.sqrt(T+1)
    assert np.linalg.norm(Hp@hist)<1e-11
    if yes:
        work=np.zeros(8,complex);work[0]=1
        psi=hist@work
        assert abs(np.vdot(psi,H@psi))<1e-10
    return H,{'Hc':Hc,'Hp':Hp,'Hin':Hin,'Hout':Hout,'legal':legal,'dim':dim}

rows=[]
for T in [2,3,4,5]:
    H,c=build_physical(T)
    eig=float(np.linalg.eigvalsh(H)[0])
    lo=Fraction(1,16*T*(T+1))
    hi=1-math.cos(math.pi/T)
    assert eig>=float(lo)-1e-10,(T,eig,lo)
    assert eig<=hi+1e-10,(T,eig,hi)
    yesH,_=build_physical(T,yes=True)
    ye=float(np.linalg.eigvalsh(yesH)[0]);assert abs(ye)<1e-9
    a=2;M=2*T+a
    old=Fraction(1,8*(a+1)*(T+1)**3*M)
    new=Fraction(1,16*T*(T+1)*M)
    gap=Fraction(1,32*T*(T+1)*M)
    assert new>old
    rows.append({'T':T,'a':a,'qubits':T+3,'dimension':c['dim'],
         'M_unit_list':M,'NO_full_ground_unscaled':format(eig,'.14f'),
         'YES_ground_unscaled':format(ye,'.14f'),
         'NO_r62_unscaled_lower_exact':str(lo),
         'NO_r62_normalized_lower_exact':str(new),
         'YES_r62_normalized_upper_exact':str(gap),
         'r62_normalized_guaranteed_gap_exact':str(gap),
         'R61_normalized_NO_lower_exact':str(old),
         'NO_normalized_numerical':format(eig/M,'.14f'),
         'sine_clock_upper_unscaled':format(hi,'.14f'),
         'comparison_factor_NO_bounds_exact':str(new/old)})

# A fully exact rational noncommuting 2x2 endpoint pair.
Q=sp.diag(0,1)
R=sp.Matrix([[sp.Rational(1,2),sp.Rational(1,2)],
             [sp.Rational(1,2),sp.Rational(1,2)]])
assert R*R==R and Q*Q==Q and Q*R!=R*Q
assert sp.simplify((Q+R).det())==sp.Rational(1,2)
exact=[]
for T in [1,2,3,4,5]:
    L=T+1
    E=sp.zeros(2*L)
    for t in range(1,L):
        i=2*t;j=2*(t-1)
        for u in range(2):
            E[j+u,j+u]+=sp.Rational(1,2)
            E[i+u,i+u]+=sp.Rational(1,2)
            E[j+u,i+u]-=sp.Rational(1,2)
            E[i+u,j+u]-=sp.Rational(1,2)
    E[0:2,0:2]+=Q
    E[2*T:2*T+2,2*T:2*T+2]+=R
    B=E-sp.eye(2*L)*sp.Rational(1,16*T*L)
    # Sylvester / rational Gaussian elimination, no floating point approximation
    Ld,Dd=B.LDLdecomposition(hermitian=True)
    pivots=[Dd[i,i] for i in range(2*L)]
    assert all(v>0 for v in pivots),(T,pivots)
    exact.append({'T':T,'matrix_dim':2*L,'certified_bound':str(sp.Rational(1,16*T*L)),
                  'positive_rational_ldl_pivots':len(pivots),
                  'minimum_ldl_pivot':str(min(pivots))})

# Independent random endpoint projector bound + path tests (not a global proof).
rng=np.random.default_rng(6262)
random_cases=0
for r in [0.2,0.35,0.5,0.75,0.9,0.98]:
    vec=np.array([math.sqrt(r),math.sqrt(1-r)])
    Rr=np.outer(vec,vec)
    Qr=np.diag([0.,1.])
    kappa=1-math.sqrt(1-r)
    assert min(np.linalg.eigvalsh(Qr+Rr))>=kappa-1e-13
    for T in [1,2,3,6,11]:
        for _ in range(20):
            x=rng.normal(size=(T+1,2))+1j*rng.normal(size=(T+1,2))
            E=(0.5*np.sum(np.abs(np.diff(x,axis=0))**2)+
                np.real(np.vdot(x[0],Qr@x[0])+np.vdot(x[-1],Rr@x[-1])))
            bound=kappa/(4*T*(T+1))*np.sum(np.abs(x)**2)
            assert E>=bound-1e-11
            random_cases+=1

result={'version':'R62','status':'PASS','date_kst':'2026-11-24',
 'scope':'Unit-copy 5-local FK, all legal and illegal clock states, exact ancilla penalty sum, not constant QPCP',
 'principal_angle_r_half_kappa_lower':'1/4',
 'endpoint_inequality':'E>=kappa/(4*T*(T+1))*sum_t ||x_t||^2',
 'actual_full_physical_models':rows,
 'exact_rational_LDL_certificates':exact,
 'random_endpoint_test_cases':random_cases,
 'important_input_audit':'R60/R61 numerical scripts used Qbad=I-|00><00| rather than H_in=sum of two individual excitation projectors; R62 checks literal H_in. The old and corrected minimum eigenvalues coincide within finite numerical precision for these examples, but the matrices are not identical.',
 'general_constant_relative_gap_QPCP':'NOT_CLOSED'}
(HERE/'R62_FINITE_CHECKS.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print('R62_PASS',len(rows),'full physical Hamiltonians',len(exact),'exact rational LDL cases',random_cases,'path tests')
for row in rows:print('T',row['T'],'NO',row['NO_full_ground_unscaled'],'bound',row['NO_r62_unscaled_lower_exact'],'factor',row['comparison_factor_NO_bounds_exact'])
