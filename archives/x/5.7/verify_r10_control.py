#!/usr/bin/env python3
"""Exact rational certification of a global control lower bound via ground-state geometry.
Floating eigensolvers only propose vectors; acceptance uses rational inertia and residuals.
"""
import json
from pathlib import Path
import numpy as np
import sympy as s
from scipy.linalg import eigh
import verify_r5 as R5
R=s.Rational; I=s.I
z=R5.build_integer_data(); G=z['G']; C=z['hc']; S=I*z['bs']; U=z['hu']; D=z['d']; n=6; EYE=s.eye(n)
# Rational Hermitian congruence / LDL inertia without pivoting. All pivots nonzero here.
def inertia(M):
    assert M==M.conjugate().T
    a=[list(M.row(k)) for k in range(M.rows)]; neg=0
    for k in range(len(a)):
        p=s.expand(a[k][k]); assert p.is_Rational and p!=0
        neg+=int(bool(p<0))
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                a[j][i]=s.expand(a[j][i]-a[j][k]*s.conjugate(a[i][k])/p)
                a[i][j]=s.conjugate(a[j][i])
    return neg

def rat(x): return R(format(float(x),'.13f'))
def rv(x): return s.Matrix([rat(v.real)+I*rat(v.imag) for v in x])
def norm2(v):
    a=s.expand((v.conjugate().T*G*v)[0]); assert a.is_Rational and a>=0; return a

def array(a):return np.array(a,dtype=complex)
Gn=array(G); Cn=array(C); Sn=array(S); Un=array(U)
rows=[]; g0=None
for k in range(201):
    x=R(k,500); co=(1-x*x)/(1+x*x); si=2*x/(1+x*x)
    H=U+co*C+si*S; J=-si*C+co*S
    Hn=Un+float(co)*Cn+float(si)*Sn; Jn=-float(si)*Cn+float(co)*Sn
    en,V=eigh(Gn@Hn,Gn); g=V[:,0]; e=rat(en[0]); j=rat(np.vdot(g,Gn@Jn@g).real)
    w=-(V[:,1:]@((V[:,1:].conj().T@Gn@Jn@g)/(en[1:]-en[0])))
    gr=rv(g); wr=rv(w)
    # Existence/uniqueness below e+6.05: inertia plus residual, norm close to 1.
    assert inertia(G*(H-(e+R('6.05'))*EYE))==1
    assert abs(norm2(gr)-1)<R('1e-11')
    assert norm2((H-e*EYE)*gr)<R('1e-10')**2
    assert abs(j)<6
    assert norm2(wr)<R('.554')**2
    assert norm2((H-e*EYE)*wr+(J-j*EYE)*gr)<R('1e-9')**2
    # true ground distance <1e-8 (normalization + gap); derivative <.555 as proved in text.
    if k==0:g0=gr
    rows.append({'tan_half_phase':float(x),'proposal_gap':float(en[1]-en[0]),'proposal_derivative_norm':float(np.sqrt(np.vdot(w,Gn@w).real))})
    if k%50==0: print('certified node',k,flush=True)
# Feasible endpoint fidelity bound: dual PSD certificate in physical Gram metric.
a=R('-5.547'); b=R('1.959'); d=R('.2449288201493057'); h=R('.4535')
P=g0*g0.conjugate().T*G
assert inertia(G*(h*EYE+a*(D-d*EYE)+b*(C+R('3.981')*EYE)-P))==0
assert h+abs(a)*R('1e-6')+R('1e-7')<R('.454')
# A cheap exact bound on cos(.83)^2 via alternating Taylor series.
z0=R('.83'); coslo=1-z0*z0/2+z0**4/24-z0**6/720
assert coslo>0 and coslo**2>R('.454')
# For F<=.105, sup|A| <= sqrt(T F)/2 < 0.725; covered by grid to A=2 atan(.4).
F0=R('.105'); T=20
assert T*F0/4<R('.725')**2 and 2*(R('.4')-R('.4')**3/3)>R('.725')
# gaps >=6, J and H'' <=6, g'' <=6. Nearest angle distance <= .002.
assert R('6.05')-R('1e-8')-2*6*R('.002')>6
assert R('.555')+6*R('.002')<R('.57')
assert R('.57')**2*T*F0<R('.83')**2
out={'exact_grid_nodes':len(rows),'ground_gap_uniform_lower':6,'projector_speed_upper':.57,'endpoint_ground_fidelity_upper':.454,'endpoint_angle_lower_rad':.83,'global_field_lower':.105,'old_lower':.052654978770048,'upper_unchanged':1.70215080583352,'proposal_max_sample_derivative':max(r['proposal_derivative_norm'] for r in rows),'nodes':rows,'all_assertions_passed':True}
Path('results/r10_control.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='nodes'})
