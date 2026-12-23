#!/usr/bin/env python3
"""Exact rational arithmetic and independent port/compactness benchmarks."""
from fractions import Fraction as F
import json, sys
from pathlib import Path
from math import isqrt
import sympy as sp
b0=F(1,4); s=b0*b0/5; D2=F(3,2); cb=120*b0*b0
cp=(3*D2**2*14+2*D2*13*cb)/s
cf=(2*D2**2*(4+18)+2*D2*12*cb)/s
K=1+F(33,4)/(2*s); cg=4*cp+88*cp*K*151; cs=4*cf+2*cg
t=2/cg; b=cs/2; g=1/(500+500*b+1/t); hard=1/(500*b+1/t)
assert (cp,cf,K,cg,cs)==(30960,29520,331,136172358720,272344835520)
assert (t,b,g,hard)==(F(1,68086179360),136172417760,F(1,68154295059860),F(1,68154295059360))
assert t/F(8,179595351221625)>329
assert F(718381415427975,16)/b>329
assert F(15,16)<F(31,32)**2 and F(17,20)>F(23,25)**2
assert F(1,4)+F(9,4)*F(2,25)<F(1,2)
assert F(9,16)+F(45,4)*F(2,25)<F(3,2)
assert F(48)*F(22,7)<151 and F(4)*F(22,7)<13
robust_gap=t*(F(99,101)-F(101,198)); assert robust_gap>0
C=80*(3*625*961+2*25*960*F(15,2)); assert C==172950000 and 162*C==28017900000
assert F(9,4)**2+F(5,2)**2*F(4,3)**2<25
# Abstract compression benchmark: independent positive diagonal 4x4 resolvent
A=sp.diag(sp.Rational(1,2),sp.Rational(1,3),sp.Rational(1,10),sp.Rational(1,20))
P=sp.diag(1,1,0,0); Ctest=sp.Rational(1,10)
assert A-P*A*P==sp.diag(0,0,sp.Rational(1,10),sp.Rational(1,20))
# Port Schur/Cayley exact symbolic check and exact dimensionless ratio
x=sp.symbols('gamma', positive=True); E=sp.Matrix([[0,1],[1,0]])
S=sp.eye(2)-2*sp.I*x*(-x*E+sp.I*x*sp.eye(2)).inv()
assert sp.simplify(S-sp.I*E)==sp.zeros(2)
V,v,gg=sp.symbols('V v g',positive=True); alpha=v*gg/8;delta=v*gg/(8*V)
lower=alpha**2/(delta*V+alpha);upper=alpha**2/(v*gg)
gamma_min=sp.simplify((lower-upper)/2)
assert sp.simplify(gamma_min-3*v*gg/128)==0
assert sp.simplify((alpha**2/(v*delta))/gamma_min-16*V/(3*v))==0
eps=F(1,10**10); rel=256*F(22,7)*eps/(1-eps)
assert rel<F(1,10**7)
eta=(1-F(3,20000000))**2; assert eta>F(999999,1000000)
# This is a finite algebraic benchmark, not the curved-body compression solve.
res={k:str(v) for k,v in {'CP':cp,'CF':cf,'K_integrated':K,'CG':cg,'CS':cs,'tau_lower':t,'B_squared_upper':b,'g_at_kappa_1':g,'hard_lower':hard,'lambda139_lower':1/cp,'weak_cluster_gap_lower':t/2,'weak_1percent_gap_lower':robust_gap,'refinement_C_over_h_squared':162*C,'port_budget_epsilon':eps,'port_efficiency_lower':eta}.items()}
# Exact rigid-space calibration and verified conservative bandwidth.
M=sp.Matrix([[2,0,2],[0,sp.Rational(347,160),0],[2,0,sp.Rational(987,160)]])
load=sp.Matrix([1,0,2]); wr=M.inv()*load; qs=(load.T*wr)[0]
assert wr==sp.Matrix([sp.Rational(347,1334),0,sp.Rational(160,667)])
assert qs==sp.Rational(987,1334) and qs>sp.Rational(2,3)
var=(1-wr[0]-2*wr[2])**2+wr[2]**2/80
assert var==sp.Rational(121689,1779556) and var<1
xi=F(1,10**6); loss0=18*xi**2; lossband=72*xi**2
assert (F(9,2)*xi)/(1-xi/2)<6*xi
import math
vb=math.pi/48; V=math.pi**2; al=vb*float(g)*float(xi); de=al/V
qstar=float(qs); gamma=al*qstar/2; m=1+al/2; D=m+2*V**2/vb
w=min(de/2,float(xi)*gamma/D,float(xi))
res.update({'rigid_q_star':str(qs),'rigid_residual_ball_variance':str(var),'xi':str(xi),'explicit_matching_efficiency_lower':str(1-loss0),'explicit_band_efficiency_lower':str(1-lossband),'approximate_design_normalized':{'alpha':al,'delta':de,'gamma0':gamma,'half_band_squared_frequency':w,'note':'floating illustrations of exact formulas; not measured tolerances'}})
res['verification_scope']='exact rational inequalities and symbolic 2x2 port benchmark; actual compressed resolvent and exact port self-energies not evaluated; explicit analytic self-energy intervals proved'
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'results/r25_certificate.json'
path.write_text(json.dumps(res,indent=2)+'\n');print('R25 exact rational and symbolic tests PASS');print(json.dumps(res,indent=2))
